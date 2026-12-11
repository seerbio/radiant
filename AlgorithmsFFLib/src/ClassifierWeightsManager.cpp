//
// Created by anichols on 9/2/23.
//

#include "ClassifierWeightsManager.h"

#include "ErrorUtils.h"
#include "EigenUtils.h"
#include "ParallelUtils.h"

#include "Eigen/Dense"
#include "Eigen/Sparse"

#include <QtConcurrent/QtConcurrent>
#include <cmath>
#include <vector>

Err ClassifierWeightsManager::buildDataClassifier1(
        const QVector<QVector<float>*> &targets,
        const QVector<QVector<float>*> &decoys,
        QVector<QVector<float>> *A,
        QVector<float> *b
        ) {

    ERR_INIT

    e = ErrorUtils::isNotEmpty(targets); ree;
    e = ErrorUtils::isEqual(targets.size(), decoys.size()); ree;
    e = ErrorUtils::isEqual(targets.front()->size(), decoys.front()->size()); ree;

    const Eigen::MatrixX<float> matTargets = EigenUtils::convertQVectorsToEigenMatrix(targets);
    const Eigen::MatrixX<float> matDecoys = EigenUtils::convertQVectorsToEigenMatrix(decoys);

    const Eigen::MatrixX<float> subtractionMat = matTargets - matDecoys;
    const Eigen::VectorX<float> subtractionMatSum = subtractionMat.colwise().sum();
    const Eigen::VectorX<float> meanMat = subtractionMatSum / matTargets.rows();

    *b = EigenUtils::convertEigenVectorToQVector(meanMat);

    const int rows = targets.size();
    const int cols = targets.front()->size();

    Eigen::MatrixX<float> matA(cols, cols);
    matA.setZero();

    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            for (int k = j; k < cols; k++) {
                matA.coeffRef(j, k) += (targets[i]->at(j) - decoys[i]->at(j) - b->at(j)) * (targets[i]->at(k) - decoys[i]->at(k) - b->at(k));
                matA.coeffRef(k, j) = matA.coeffRef(j, k);
            }
        }
    }

    matA /= static_cast<float>(rows - 1);
    for (int i = 0; i < cols; i++) {
        matA.coeffRef(i, i) += std::numeric_limits<float>::min();
    }

    *A = EigenUtils::convertEigenMatrixToQVectors(matA);

    ERR_RETURN
}

namespace {

    struct ParallelLogicInput {
        QVector<QVector<float>*> targets;
        QVector<QVector<float>*> decoys;
        Eigen::VectorX<float> matTargetsSumMean;
        Eigen::VectorX<float> matDecoysSumMean;
    };

    EIGEN_DONT_INLINE Eigen::MatrixX<float> aMatrixParallelLogicOriginal(const ParallelLogicInput &input) {

        const int rows = input.targets.size();
        const int cols = input.targets.front()->size();

        Eigen::MatrixX<double> matA(cols, cols);
        matA.setZero();

        for (int i = 0; i < rows; i++) {
            for (int j = 0; j < cols; j++) {
                for (int k = j; k < cols; k++) {
                    matA.coeffRef(j, k) += 0.5 *
                                           ((input.decoys[i]->at(j) - input.matDecoysSumMean[j]) * (input.decoys[i]->at(k) - input.matDecoysSumMean[k]) +
                                            (input.targets[i]->at(j) - input.matTargetsSumMean[j]) * (input.targets[i]->at(k) - input.matTargetsSumMean[k]));
                    matA.coeffRef(k, j) = matA.coeffRef(j, k);
                }
            }
        }

        return matA.cast<float>();
    }

    bool requiresOriginalCovariance(const ParallelLogicInput &input) {
        // Keep exceptional arithmetic, including NaN payload propagation, in
        // the original loop. This bound also prevents float product overflow.
        constexpr float maxCenteredMagnitude = 1.0e18f;
        const int cols = input.targets.front()->size();
        for (int i = 0; i < input.targets.size(); ++i) {
            for (int j = 0; j < cols; ++j) {
                const float d = input.decoys[i]->at(j) - input.matDecoysSumMean[j];
                const float t = input.targets[i]->at(j) - input.matTargetsSumMean[j];
                if (!std::isfinite(d) || !std::isfinite(t)
                    || std::abs(d) > maxCenteredMagnitude
                    || std::abs(t) > maxCenteredMagnitude) {
                    return true;
                }
            }
        }
        return false;
    }

    Eigen::MatrixX<float> aMatrixParallelLogic(const ParallelLogicInput &input) {
        if (requiresOriginalCovariance(input)) {
            return aMatrixParallelLogicOriginal(input);
        }
        const int rows = input.targets.size();
        const int cols = input.targets.front()->size();
        Eigen::MatrixX<double> matA(cols, cols);
        matA.setZero();
        std::vector<float> decoyCentered(cols), targetCentered(cols);
        for (int i = 0; i < rows; ++i) {
            for (int j = 0; j < cols; ++j) {
                decoyCentered[j] = input.decoys[i]->at(j) - input.matDecoysSumMean[j];
                targetCentered[j] = input.targets[i]->at(j) - input.matTargetsSumMean[j];
            }
            // Visit contiguous cells while preserving each cell's original
            // row accumulation order and float expression.
            for (int k = 0; k < cols; ++k) {
                for (int j = 0; j <= k; ++j) {
                    matA.coeffRef(j, k) += 0.5 *
                        (decoyCentered[j] * decoyCentered[k]
                         + targetCentered[j] * targetCentered[k]);
                }
            }
        }
        for (int j = 0; j < cols; ++j) {
            for (int k = j + 1; k < cols; ++k) {
                matA.coeffRef(k, j) = matA.coeffRef(j, k);
            }
        }
        return matA.cast<float>();
    }

    Err buildParallelLogicInput(
        const QVector<QVector<float>*> &targets,
        const QVector<QVector<float>*> &decoys,
        const Eigen::VectorX<float> &matTargetsSumMean,
        const Eigen::VectorX<float> &matDecoysSumMean,
        int trancheCountOverride,
        QVector<ParallelLogicInput> *parallelLogicInputs
        ) {

        ERR_INIT

        e = ErrorUtils::isNotEmpty(targets); ree;
        e = ErrorUtils::isEqual(targets.size(), decoys.size()); ree;
        e = ErrorUtils::isEqual(targets.front()->size(), decoys.front()->size()); ree;

        // Keep target/decoy grouping identical. Workflow LDA can override this
        // count to make covariance reductions invariant to worker thread count.
        const int threadCount = trancheCountOverride > 0
            ? trancheCountOverride
            : ParallelUtils::globalThreadPoolThreadCount();

        QVector<QVector<QVector<float>*>> targetsTranched;
        e = ParallelUtils::trancheVectorForParallelization(
            targets,
            std::min(targets.size(), threadCount),
            &targetsTranched
            ); ree;

        QVector<QVector<QVector<float>*>> decoysTranched;
        e = ParallelUtils::trancheVectorForParallelization(
            decoys,
            std::min(targets.size(), threadCount),
            &decoysTranched
            ); ree;

        e = ErrorUtils::isEqual(targetsTranched.size(), decoysTranched.size()); ree;

        for (int i = 0; i < targetsTranched.size(); i++) {
            ParallelLogicInput parallelLogicInput;
            parallelLogicInput.targets = targetsTranched[i];
            parallelLogicInput.decoys = decoysTranched[i];
            parallelLogicInput.matDecoysSumMean = matDecoysSumMean;
            parallelLogicInput.matTargetsSumMean = matTargetsSumMean;

            parallelLogicInputs->push_back(parallelLogicInput);
        }

        ERR_RETURN
    }

}//namespace
Err ClassifierWeightsManager::buildDataClassifier2(
        const QVector<QVector<float>*> &targets,
        const QVector<QVector<float>*> &decoys,
        QVector<QVector<float>> *A,
        QVector<float> *b
) {

    return buildDataClassifier2(targets, decoys, A, b, -1);
}

Err ClassifierWeightsManager::buildDataClassifier2(
        const QVector<QVector<float>*> &targets,
        const QVector<QVector<float>*> &decoys,
        QVector<QVector<float>> *A,
        QVector<float> *b,
        int trancheCountOverride
) {

    ERR_INIT

    e = ErrorUtils::isNotEmpty(targets); ree;
    e = ErrorUtils::isEqual(targets.size(), decoys.size()); ree;
    e = ErrorUtils::isEqual(targets.front()->size(), decoys.front()->size()); ree;

    const int rows = targets.size();
    const int cols = targets.front()->size();

    Eigen::MatrixX<float> matTargets(rows, cols);
    Eigen::MatrixX<float> matDecoys(rows, cols);
    if (rows >= 8192) {
        const int chunks = qBound(1, ParallelUtils::globalThreadPoolThreadCount(), rows);
        const int chunkSize = (rows + chunks - 1) / chunks;
        QVector<QFuture<void>> futs;
        futs.reserve(chunks);
        for (int c = 0; c < chunks; ++c) {
            const int start = c * chunkSize;
            const int end = std::min(rows, start + chunkSize);
            if (start >= end) break;
            futs.push_back(QtConcurrent::run([&targets, &decoys, &matTargets, &matDecoys, cols, start, end]() {
                for (int i = start; i < end; ++i) {
                    const float *tSrc = targets.at(i)->constData();
                    const float *dSrc = decoys.at(i)->constData();
                    for (int j = 0; j < cols; ++j) {
                        matTargets.coeffRef(i, j) = tSrc[j];
                        matDecoys.coeffRef(i, j) = dSrc[j];
                    }
                }
            }));
        }
        for (auto &f : futs) f.waitForFinished();
    } else {
        for (int i = 0; i < rows; ++i) {
            const float *tSrc = targets.at(i)->constData();
            const float *dSrc = decoys.at(i)->constData();
            for (int j = 0; j < cols; ++j) {
                matTargets.coeffRef(i, j) = tSrc[j];
                matDecoys.coeffRef(i, j) = dSrc[j];
            }
        }
    }

    const Eigen::VectorX<float> matTargetsSum = matTargets.colwise().sum();
    const Eigen::VectorX<float> matDecoysSum = matDecoys.colwise().sum();

    const Eigen::VectorX<float> matTargetsSumMean = matTargetsSum / matTargets.rows();
    const Eigen::VectorX<float> matDecoysSumMean = matDecoysSum / matTargets.rows();

    const Eigen::MatrixX<float> subtractionMat = matTargets - matDecoys;
    const Eigen::VectorX<float> subtractionMatSum = subtractionMat.colwise().sum();
    const Eigen::VectorX<float> meanMat = subtractionMatSum / matTargets.rows();

    *b = EigenUtils::convertEigenVectorToQVector(meanMat);

    Eigen::MatrixX<float> matA(cols, cols);
    matA.setZero();

    QElapsedTimer et;
    et.start();

#define BUILD_CLASS2_PARALLEL
#ifdef BUILD_CLASS2_PARALLEL

    QVector<ParallelLogicInput> parallelLogicInputs;
    e = buildParallelLogicInput(
        targets,
        decoys,
        matTargetsSumMean,
        matDecoysSumMean,
        trancheCountOverride,
        &parallelLogicInputs
        ); ree;

    QFuture<Eigen::MatrixX<float>> futures = QtConcurrent::mapped(
        parallelLogicInputs,
        aMatrixParallelLogic
        );
    futures.waitForFinished();

    for (const Eigen::MatrixX<float>& mat : futures) {
        matA += mat;
    }

#else
    ParallelLogicInput input;
    input.targets = targets;
    input.decoys = decoys;
    input.matTargetsSumMean = matTargetsSumMean;
    input.matDecoysSumMean = matDecoysSumMean;
    matA = aMatrixParallelLogic(input);
#endif

    matA /= rows - 1;
    for (int i = 0; i < cols; i++) {
        matA.coeffRef(i, i) += std::numeric_limits<float>::min();
    }

    *A = EigenUtils::convertEigenMatrixToQVectors(matA);

    ERR_RETURN
}

namespace {

    bool allMatAInputsAreSameSize(const QVector<QVector<float>> &matA) {

        const int matSize = matA.front().size();
        const auto allOfLogic = [matSize](const QVector<float> &v){return v.size() == matSize;};

        return std::all_of(matA.begin(), matA.end(), allOfLogic);
    }


}//namespace
Err ClassifierWeightsManager::fitWeights(
        const QVector<QVector<float>> &matA,
        const QVector<float> &vecB,
        QVector<float> *weights
) {

    ERR_INIT

    e = ErrorUtils::isNotEmpty(matA); ree;
    e = ErrorUtils::isNotEmpty(vecB); ree;
    e = ErrorUtils::isTrue(allMatAInputsAreSameSize(matA)); ree;
    e = ErrorUtils::isEqual(matA.front().size(), vecB.size()); ree;

    const Eigen::MatrixX<double> A = EigenUtils::convertQVectorsToEigenMatrix(matA).cast<double>();
    const Eigen::VectorX<double> b = EigenUtils::convertQVectorToEigenVector(vecB).cast<double>();

    // double lambda = 0.001; //TODO auto set this
    // Eigen::MatrixX<float> Areg = A + lambda * Eigen::MatrixX<float>::Identity(A.rows(), A.cols());
    //

    Eigen::VectorX<double> x = A.fullPivHouseholderQr().solve(b);

    // Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qrDecomp(A);
    // x = qrDecomp.solve(b);

    const Eigen::VectorX<float> xF = x.cast<float>();
    *weights = EigenUtils::convertEigenVectorToQVector(xF);

    ERR_RETURN
}

Err ClassifierWeightsManager::applyWeights(
        const QVector<QVector<float>*> &matA,
        const QVector<float> &weights,
        QVector<float> *results
        ) {

    ERR_INIT

    e = ErrorUtils::isNotEmpty(matA); ree;
    e = ErrorUtils::isFalse(matA.front()->isEmpty()); ree;
    e = ErrorUtils::isEqual(matA.front()->size(), weights.size()); ree;

    const Eigen::MatrixX<float> A = EigenUtils::convertQVectorsToEigenMatrix(matA);
    const Eigen::VectorX<float> x = EigenUtils::convertQVectorToEigenVector(weights);

    const Eigen::VectorX<float> b = A * x;

    *results = EigenUtils::convertEigenVectorToQVector(b);

    ERR_RETURN
}
