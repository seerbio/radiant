//
// Created by anichols on 9/26/23.
//

#include "FDRCLassifierNeuralNet.h"

#include "BiophysicalCalcs.h"
#include "CandidateScores.h"
#include "EigenUtils.h"
#include "GlobalSettings.h"
#include "ParallelUtils.h"
#include "TargetDecoyCandidatePair.h"

#include <array>
#include <cstddef>
#include <limits>
#include <random>
#include <vector>


FDRCLassifierNeuralNet::FDRCLassifierNeuralNet()
: m_epochs(-1)
, m_batchSize(-1)
, m_learningRate(-1.0)
, m_isInit(false)
, m_threadCount(8)
, m_baggingSize(6)
, m_nodesFraction(0.5)
, m_focalLossGamma(0.0)
, m_shuffleEachEpoch(false)
{}

FDRCLassifierNeuralNet::~FDRCLassifierNeuralNet() {
    // for (CandidateClassifier *cc : m_candidateClassifiers) {
    //     delete cc;
    // }
    // }
}

Err FDRCLassifierNeuralNet::init(
        int epochs,
        int baggingSize,
        int batchSize,
        double learningRate,
        double nodesFraction,
        float focalLossGamma,
        int threadCount,
        bool shuffleEachEpoch
        ) {

    ERR_INIT

    e = ErrorUtils::isTrue(epochs > 0); ree;
    e = ErrorUtils::isTrue(baggingSize >= 1); ree;
    e = ErrorUtils::isTrue(batchSize > 0); ree;
    e = ErrorUtils::isTrue(threadCount > 0); ree;
    e = ErrorUtils::isTrue(learningRate > 0 & learningRate < 1 & !MathUtils::tZero(learningRate)); ree;

    m_epochs = epochs;
    m_baggingSize = baggingSize;
    m_batchSize = batchSize;
    m_learningRate = learningRate;
    m_threadCount = threadCount;
    m_nodesFraction = nodesFraction;
    m_focalLossGamma = focalLossGamma;
    m_shuffleEachEpoch = shuffleEachEpoch;

    m_isInit = true;

    ERR_RETURN
}

Err FDRCLassifierNeuralNet::exec(
        const QVector<QVector<float>> &xData,
        const QVector<float> &yData,
        int seed,
        int verbosity,
        QVector<float> *meanPredictions
        ) {

    ERR_INIT

    e = ErrorUtils::isTrue(m_isInit); ree;
    e = ErrorUtils::isNotEmpty(xData); ree;

    e = trainClassifier(
            xData,
            yData,
            seed,
            verbosity
            ); ree;

    e = predictBaggedClassifiers(xData, meanPredictions); ree;

    ERR_RETURN
}

Err FDRCLassifierNeuralNet::trainClassifier(
        const QVector<QVector<float>> &xData,
        const QVector<float> &yData,
        int seed,
        int verbosity
        ) {

    ERR_INIT

    e = ErrorUtils::isNotEmpty(xData); ree;
    e = ErrorUtils::isEqual(xData.size(), yData.size());

    e = trainBaggedNeuralNets(
            xData,
            yData,
            seed,
            verbosity
            ); ree;

    ERR_RETURN
}

QPair<Err, CandidateClassifier *> FDRCLassifierNeuralNet::trainSingleNeuralNet(
        const QVector<QVector<float>> &xData,
        const QVector<float> &yData,
        int seed,
        int bag,
        int verbosity
        ) const {

    ERR_INIT

    e = ErrorUtils::isTrue(m_isInit);
    if (e) {
        return {e, nullptr};
    }
    e = ErrorUtils::isNotEmpty(xData);
    if (e) {
        return {e, nullptr};
    }
    e = ErrorUtils::isEqual(xData.size(), yData.size());
    if (e) {
        return {e, nullptr};
    }
    e = ErrorUtils::isTrue(bag >= 0 && bag < m_baggingSize);
    if (e) {
        return {e, nullptr};
    }

    auto *candidateClassifier = new CandidateClassifier();
    const bool trainingCompletedNoErrors = candidateClassifier->trainCandidateClassifier(
            xData,
            yData,
            m_epochs,
            m_batchSize,
            m_learningRate,
            bag + S_GLOBAL_SETTINGS.NUMBER_OF_THE_BEAST + seed,
            m_nodesFraction,
            m_focalLossGamma,
            verbosity,
            m_shuffleEachEpoch
            );
    if (!trainingCompletedNoErrors) {
        delete candidateClassifier;
        return {eError, nullptr};
    }

    return {eNoError, candidateClassifier};
}

QPair<Err, CandidateClassifier *> FDRCLassifierNeuralNet::trainSingleNeuralNetFlat(
        const std::vector<float> &xFlat,
        const std::vector<float> &yFlat,
        int64_t numRows,
        int inputSize,
        int seed,
        int bag,
        int verbosity
        ) const {

    ERR_INIT

    e = ErrorUtils::isTrue(m_isInit);
    if (e) {
        return {e, nullptr};
    }
    const bool shapeIsValid
        = numRows > 0
       && inputSize > 0
       && static_cast<std::uint64_t>(numRows)
            <= std::numeric_limits<std::size_t>::max() / static_cast<std::size_t>(inputSize)
       && xFlat.size() == static_cast<std::size_t>(numRows) * static_cast<std::size_t>(inputSize)
       && yFlat.size() == static_cast<std::size_t>(numRows);
    e = ErrorUtils::isTrue(shapeIsValid);
    if (e) {
        return {e, nullptr};
    }
    e = ErrorUtils::isTrue(bag >= 0 && bag < m_baggingSize);
    if (e) {
        return {e, nullptr};
    }

    auto *candidateClassifier = new CandidateClassifier();
    const bool trainingCompletedNoErrors = candidateClassifier->trainCandidateClassifierFlat(
        xFlat.data(),
        yFlat.data(),
        numRows,
        inputSize,
        m_epochs,
        m_batchSize,
        m_learningRate,
        bag + S_GLOBAL_SETTINGS.NUMBER_OF_THE_BEAST + seed,
        m_nodesFraction,
        m_focalLossGamma,
        verbosity,
        m_shuffleEachEpoch);
    if (!trainingCompletedNoErrors) {
        delete candidateClassifier;
        return {eError, nullptr};
    }

    return {eNoError, candidateClassifier};
}

Err FDRCLassifierNeuralNet::appendCandidateClassifier(CandidateClassifier *candidateClassifier) {

    ERR_INIT

    e = ErrorUtils::isTrue(candidateClassifier != nullptr); ree;
    m_candidateClassifiers.push_back(candidateClassifier);

    ERR_RETURN
}

namespace {

    struct CandidateClassifierParallelInput {
        CandidateClassifier *candidateClassifier = nullptr;
        QVector<QVector<float>> xData;
        QVector<float> yData;
        int epochs = -1;
        int batchSize = -1;
        double learningRate = -1.0;
        double nodesFraction = -1.0;
        float focalLossGamma = 0.0;
        bool shuffleEachEpoch = false;
        int bag = -1;
    };

    Err trainingLogic(
        const CandidateClassifierParallelInput &input,
        int verbosity
        ) {

        ERR_INIT

        QMutex mutex;
        mutex.lock();

        e = ErrorUtils::isNotEmpty(input.xData); ree;
        e = ErrorUtils::isEqual(input.xData.size(), input.yData.size()); ree;

        bool trainingCompletedNoErrors = input.candidateClassifier->trainCandidateClassifier(
                input.xData,
                input.yData,
                input.epochs,
                input.batchSize,
                input.learningRate,
                input.bag,
                input.nodesFraction,
                input.focalLossGamma,
                verbosity,
                input.shuffleEachEpoch
        );
        e = ErrorUtils::isTrue(trainingCompletedNoErrors); ree;

        mutex.unlock();

        ERR_RETURN
    }

}//namespace
Err FDRCLassifierNeuralNet::trainBaggedNeuralNets(
        const QVector<QVector<float>> &xData,
        const QVector<float> &yData,
        int seed,
        int verbosity
        ) {

    ERR_INIT

    e = ErrorUtils::isNotEmpty(xData);
    e = ErrorUtils::isEqual(xData.size(), yData.size()); ree;

    QElapsedTimer et;
    et.start();

    QVector<CandidateClassifierParallelInput> parallelInputs;
    for (int bag = 0; bag < m_baggingSize; bag++) {

        auto *candidateClassifier = new CandidateClassifier();
        m_candidateClassifiers.push_back(candidateClassifier);

        CandidateClassifierParallelInput ccpi;
        ccpi.candidateClassifier = candidateClassifier;
        ccpi.xData = xData;
        ccpi.yData = yData;
        ccpi.epochs = m_epochs;
        ccpi.batchSize = m_batchSize;
        ccpi.learningRate = m_learningRate;
        ccpi.nodesFraction = m_nodesFraction;
        ccpi.focalLossGamma = m_focalLossGamma;
        ccpi.shuffleEachEpoch = m_shuffleEachEpoch;
        ccpi.bag = bag + S_GLOBAL_SETTINGS.NUMBER_OF_THE_BEAST + seed;

        parallelInputs.push_back(ccpi);
    }

// #define PARALLEL_TRAIN_NN
#ifdef PARALLEL_TRAIN_NN
    const auto trainingLogicBinder = std::bind(
        trainingLogic,
        std::placeholders::_1,
        verbosity
        );

    QFuture<Err> futures = QtConcurrent::mapped(
            parallelInputs,
            trainingLogicBinder
            );
    futures.waitForFinished();

    for (const Err &result : futures) {
        e = result; ree;
    }
#else
    for (const CandidateClassifierParallelInput &ccpi : parallelInputs) {
        e = trainingLogic(ccpi, verbosity); ree;
    }
#endif

    qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed())
            << "Neural nets trained in:"
            << et.elapsed()
            << "mSec";
    ERR_RETURN
}

Err FDRCLassifierNeuralNet::predictBaggedClassifiers(
        const QVector<QVector<float>> &allDataVecs,
        QVector<float> *meanPredictions
        ) {

    ERR_INIT
    e = ErrorUtils::isNotEmpty(m_candidateClassifiers); ree;
    e = ErrorUtils::isNotEmpty(allDataVecs); ree;

    Eigen::VectorX<double> predictionsSum(allDataVecs.size());ree
    predictionsSum.setZero();

    for (const CandidateClassifier *cc : m_candidateClassifiers) {

        QVector<float> predictions;
        const bool predictionOK = cc->predict(
                allDataVecs,
                &predictions
                );
        e = ErrorUtils::isTrue(predictionOK); ree;

        QVector<double> predictionsDouble(predictions.begin(), predictions.end());

        const Eigen::VectorX<double> tranchePred = EigenUtils::convertQVectorToEigenVector(predictionsDouble);
        predictionsSum += tranchePred;
    }

    predictionsSum /= static_cast<double>(m_baggingSize);

    const QVector<double> vD = EigenUtils::convertEigenVectorToQVector(predictionsSum);

    *meanPredictions = QVector<float>(vD.begin(), vD.end());

    ERR_RETURN
}

Err FDRCLassifierNeuralNet::predictBaggedClassifiersFlat(
        const std::vector<float> &xFlat,
        int64_t numRows,
        int inputSize,
        QVector<float> *meanPredictions
        ) {

    ERR_INIT
    e = ErrorUtils::isNotEmpty(m_candidateClassifiers); ree;
    e = ErrorUtils::isTrue(
        numRows > 0
            && numRows <= std::numeric_limits<int>::max()
            && inputSize > 0
            && static_cast<std::uint64_t>(numRows)
                <= std::numeric_limits<std::size_t>::max() / static_cast<std::size_t>(inputSize)
            && xFlat.size() == static_cast<std::size_t>(numRows) * static_cast<std::size_t>(inputSize)
            && meanPredictions != nullptr
        ); ree;

    std::vector<double> predictionsSum(static_cast<size_t>(numRows), 0.0);
    for (const CandidateClassifier *candidateClassifier : m_candidateClassifiers) {
        QVector<float> predictions;
        const bool predictionOK = candidateClassifier->predictFlat(
            xFlat.data(),
            numRows,
            inputSize,
            &predictions);
        e = ErrorUtils::isTrue(predictionOK); ree;
        e = ErrorUtils::isEqual(predictions.size(), static_cast<int>(numRows)); ree;
        const float *predictionData = predictions.constData();
        for (int64_t i = 0; i < numRows; ++i) {
            predictionsSum[static_cast<size_t>(i)] += static_cast<double>(predictionData[i]);
        }
    }

    meanPredictions->resize(static_cast<int>(numRows));
    float *meanPredictionData = meanPredictions->data();
    const double baggingSize = static_cast<double>(m_baggingSize);
    for (int64_t i = 0; i < numRows; ++i) {
        meanPredictionData[i] = static_cast<float>(
            predictionsSum[static_cast<size_t>(i)] / baggingSize);
    }

    ERR_RETURN
}

Err FDRCLassifierNeuralNet::countScoreCandidatesByFDR(
        const QVector<CandidateScores> &candidateScores,
        double qValueThreshold,
        int *targetCountBelowFDRThreshold
) {

    ERR_INIT

    e = ErrorUtils::isNotEmpty(candidateScores); ree;
    e = ErrorUtils::isTrue(qValueThreshold > 0.0); ree;

    const auto countLogic = [qValueThreshold](const CandidateScores &cs){
        return cs.qValue < qValueThreshold;
    };

    *targetCountBelowFDRThreshold
            = static_cast<int>(std::count_if(candidateScores.begin(), candidateScores.end(), countLogic));

    ERR_RETURN
}

Err FDRCLassifierNeuralNet::countScoreCandidatesByFDR(
        QVector<CandidateScores*> &candidateScores,
        double qValueThreshold,
        int *targetCountBelowFDRThreshold
) {

    ERR_INIT

    e = ErrorUtils::isNotEmpty(candidateScores); ree;
    e = ErrorUtils::isTrue(qValueThreshold > 0.0); ree;

    const auto countLogic = [qValueThreshold](const CandidateScores *cs){
        return cs->qValue < qValueThreshold;
    };

    *targetCountBelowFDRThreshold
            = static_cast<int>(std::count_if(candidateScores.begin(), candidateScores.end(), countLogic));

    ERR_RETURN
}

Err FDRCLassifierNeuralNet::outputFDRResults(
        const QVector<CandidateScores> &candidateScores,
        bool verbose,
        QMap<int, int> *fdrVsCount
        ) {

    ERR_INIT

    const QVector<double> fdrFractions = {0.5, 0.2, 0.1, 0.05, 0.02, 0.01};
    for (double fdrThresh : fdrFractions) {
        int foundAtThreshold;
        e = FDRCLassifierNeuralNet::countScoreCandidatesByFDR(
                candidateScores,
                fdrThresh,
                &foundAtThreshold
        ); ree;
        const int fdrPercent = static_cast<int>(fdrThresh * 100);
        fdrVsCount->insert(fdrPercent, foundAtThreshold);

        if (!verbose) {
            continue;
        }

        QString builder;
        for (auto it = fdrVsCount->begin(); it != fdrVsCount->end(); ++it) {
            const QString &k = QString::number(it.key());
            builder += k + "%: " + QString::number(it.value()) + " | ";
        }

        if (verbose > 0) {
            qDebug() << "PSMs found:" << builder;
        }
    }

    ERR_RETURN
}

Err FDRCLassifierNeuralNet::outputFDRResults(
        QVector<CandidateScores*> &candidateScores,
        int verbose,
        QMap<int, int> *fdrVsCount
        ) {

    ERR_INIT

    const QVector<double> fdrFractions = {0.5, 0.2, 0.1, 0.05, 0.02, 0.01};
    const int n = candidateScores.size();
    if (n >= 4096) {
        const int chunks = qBound(1, ParallelUtils::globalThreadPoolThreadCount(), n);
        const int chunkSize = (n + chunks - 1) / chunks;
        std::vector<std::array<int, 6>> chunkCounts(static_cast<size_t>(chunks));
        CandidateScores *const *scores = candidateScores.constData();
        QVector<QFuture<void>> futures;
        futures.reserve(chunks);
        for (int c = 0; c < chunks; ++c) {
            const int start = c * chunkSize;
            const int end = std::min(n, start + chunkSize);
            if (start >= end) break;
            futures.push_back(QtConcurrent::run([scores, &chunkCounts, c, start, end]() {
                std::array<int, 6> localCounts{};
                for (int i = start; i < end; ++i) {
                    const double qValue = scores[i]->qValue;
                    if (qValue < 0.5) {
                        ++localCounts[0];
                        if (qValue < 0.2) {
                            ++localCounts[1];
                            if (qValue < 0.1) {
                                ++localCounts[2];
                                if (qValue < 0.05) {
                                    ++localCounts[3];
                                    if (qValue < 0.02) {
                                        ++localCounts[4];
                                        if (qValue < 0.01) {
                                            ++localCounts[5];
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
                chunkCounts[static_cast<size_t>(c)] = localCounts;
            }));
        }
        for (auto &future : futures) future.waitForFinished();

        std::array<int, 6> totalCounts{};
        for (int c = 0; c < chunks; ++c) {
            for (int i = 0; i < 6; ++i) {
                totalCounts[static_cast<size_t>(i)] += chunkCounts[static_cast<size_t>(c)][static_cast<size_t>(i)];
            }
        }
        for (int i = 0; i < 6; ++i) {
            fdrVsCount->insert(
                static_cast<int>(fdrFractions.at(i) * 100),
                totalCounts[static_cast<size_t>(i)]);
        }
    } else {
        for (double fdrThresh : fdrFractions) {
            int foundAtThreshold;
            e = FDRCLassifierNeuralNet::countScoreCandidatesByFDR(
                    candidateScores,
                    fdrThresh,
                    &foundAtThreshold
            ); ree;
            const int fdrPercent = static_cast<int>(fdrThresh * 100);
            fdrVsCount->insert(fdrPercent, foundAtThreshold);
        }
    }

    QString outputString;
    e = outPutFDRCounts(*fdrVsCount, &outputString); ree;

    if (verbose > 0) {
        qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed()) << "PSMs found:" << qPrintable(outputString);
    }

    ERR_RETURN
}

Err FDRCLassifierNeuralNet::outPutFDRCounts(
    const QMap<int, int> &fdrVsCount,
    QString *outputString
    ) {

    ERR_INIT
    e = ErrorUtils::isNotEmpty(fdrVsCount); ree;

    QStringList builder;
    for (auto it = fdrVsCount.begin(); it != fdrVsCount.end(); ++it) {
        const QString &k = QString::number(it.key());
        builder.push_back(k + "%: " + QString::number(it.value()));
    }

    *outputString = builder.join(" | ");

    ERR_RETURN
}
