//
// Created by anichols on 1/9/24.
//

#include "DiscriminantScoretron.h"

#include "ClassifierWeightsManager.h"
#include "ParallelUtils.h"

#include <QtConcurrent/QtConcurrent>

#include "EigenUtils.h"


QVector<Features> DiscriminantScoretron::featuresCalibration() {
    const QVector<Features> baseFeatures = {
        CosineSimSum100GreaterThan80,
        CosineSimSpectrumOverTimeCubed,
        CosineSimSpectrumStDev,
        CosineSim100MS1,
        Ms1IntensityFoundApex100IM,
        Ms1MzStDevFound100,
        CosineSim100MS1Iso1,
        CosineSim100MS1Iso2,
        CosineSimSpectrumCubed,
        CosineSimSum45,
        CosineSimSumTop,
        CosineSimSumBottom,
        TopBottomRatio,
        TopBottomRatioNorm,
        PeakShapeRatio1,
        PeakShapeRatio2,
        PeakShapeRatio3,
        MatrixZeroPercentage,
        MzPPMMeanAbs,
        FoundB,
        FoundY,
        FoundPercent,
        DiscScoresCount,
        DiscScoresMean,
        DiscScoresStDev,
        DiscScore1stRunnerUpDiff,
        DiscScore2ndRunnerUpDiff,
        IonMobilityDeltaAbs,
        IonMobilityPdAbs,
    	MzFoundOverCount650,
			MzFoundUnderCount650,
    	MzPeakLengthsMean,
    	MzPeakLengthsStd
    };

    return baseFeatures;
}

QVector<Features> DiscriminantScoretron::featuresOptimization() {

    const QVector<Features> vec = {
        CosineSimSum100GreaterThan80,
        CosineSimSpectrumOverTimeCubed,
        CosineSimSpectrumStDev,
        CosineSimSum100MS1,
        CosineSim100MS1,
        Ms1IntensityFoundApex100IM,
        CosineSim100MS1Iso1,
        CosineSim100MS1Iso2,
        MonoPreMonoRatio,
        CosineSimSpectrumCubed,
        CosineSimSum45,
        CosineSimSumTop,
        CosineSimSumBottom,
        TopBottomRatio,
        TopBottomRatioNorm,
        PeakShapeRatio1,
        PeakShapeRatio2,
        PeakShapeRatio3,
        MatrixZeroPercentage,
        MzPPMMeanAbs,
    	MzPPMStd,
        FoundY,
        FoundPercent,
        CosineSimSum100Top12,
        ScanTimeDeltaAbs,
        ScanTimePdAbs,
        ShadowsCosineSimSum,
        TotalIntensityLog,
        CosineSimSum100Window1p5X,
        CosineSimSum100Window2X,
        TargetWindowLocationAbs,
        IonMobilityDeltaAbs,
        IonMobilityPdAbs,
        Ms2IonMobilityWeightedDeltaAbs,
        Ms2IonMobilityApexDeltaAbsMean,
        Ms2IonMobilityMatchedIonFraction,
    	MzPeakLengthsStd
        };

    return vec;
}

QVector<Features> DiscriminantScoretron::featuresNeuralNetwork() {
    const QVector<Features> nnFeatures = {
                CosineSimSum100,
                CosineSimSum100Top12,
                CosineSimSum100GreaterThan80,
                AllignedMaxIndexesCount,

                CosineSim100MS1,
                Ms1IntensityFoundApex100IM,
                CosineSimSpectrumCubed,
                KlDivSpectrumCubeRoot,
                CosineSimSum45,
                CosineSimSumTop,
                CosineSimSumBottom,
                TopBottomRatio,
                TopBottomRatioNorm,
                Charge,
                ScanTimeDelta,
                ScanTimeDeltaAbs,
                ScanTimePd,
                ScanTimePdAbs,
                ScanIonCount,
                MzNorm,
                Mass,
                KlDivSpectrum,
                CosineSimSpectrum,
                CosineSim45MS1,
                CosineSim100MS1PreMono,
                CosineSim100MS1Iso1,
                CosineSim100MS1Iso2,
                PeptideLengthNorm,
                ScanTimePredicted,
                TheoFragmentCount,
                TotalIntensityLog,
                PeakShapeRatio1,
                PeakShapeRatio2,
                PeakShapeRatio3,
                ShadowsCosineSimSum,
                IRTPredicted,
                IntensityFoundMaxNorm1,
                IntensityFoundMaxNorm2,
                IntensityFoundMaxNorm3,
                IntensityFoundMaxNorm4,
                IntensityFoundMaxNorm5,
                IntensityFoundMaxNorm6,
                IntensityFoundMaxNorm7,
                IntensityFoundMaxNorm8,
                IntensityFoundMaxNorm9,
                IntensityFoundMaxNorm10,
                IntensityFoundMaxNorm11,
                IntensityFoundMaxNorm12,
                AminoAcidCountA,
                AminoAcidCountC,
                AminoAcidCountD,
                AminoAcidCountE,
                AminoAcidCountF,
                AminoAcidCountG,
                AminoAcidCountH,
                AminoAcidCountI,
                AminoAcidCountK,
                AminoAcidCountL,
                AminoAcidCountM,
                AminoAcidCountN,
                AminoAcidCountP,
                AminoAcidCountQ,
                AminoAcidCountR,
                AminoAcidCountS,
                AminoAcidCountT,
                AminoAcidCountV,
                AminoAcidCountW,
                AminoAcidCountY,
                AminoAcidCountB,
                AminoAcidCountJ,
                AminoAcidCountO,
                AminoAcidCountU,
                AminoAcidCountX,
                AminoAcidCountZ,
                AltTargetKeyIdDiscScoreChargeOG_alt,
                AltTargetKeyIdDiscScoreCharge1_1,
                AltTargetKeyIdDiscScoreCharge1_2,
                AltTargetKeyIdDiscScoreCharge2_1,
                AltTargetKeyIdDiscScoreCharge2_2,
                AltTargetKeyIdDiscScoreCharge3_1,
                AltTargetKeyIdDiscScoreCharge3_2,
                AltTargetKeyIdDiscScoreCharge4_1,
                AltTargetKeyIdDiscScoreCharge4_2,
                AltTargetKeyIdTimeDeltaCharge1_1,
                AltTargetKeyIdTimeDeltaCharge2_1,
                AltTargetKeyIdTimeDeltaCharge3_1,
                AltTargetKeyIdTimeDeltaCharge4_1,
                // Ms1MzMeanFound100,
                // Ms1MzMeanFoundPreMono,
                // Ms1MzMeanFound100PPM,
                // Ms1MzMeanFoundPreMonoPPM,
                // Ms1MzStDevFound100,
                // Ms1MzStDevFoundPreMono,
                Ms1IntensityFound100,
                Ms1IntensityFound45,
                Ms1IntensityFoundPreMono,
                Ms1IntensityFoundIso1,
                Ms1IntensityFoundIso2,
                CosineSimSpectrumOverTime,
                CosineSimSpectrumOverTimeCubed,
                CosineSimSpectrumStDev,
                CosineSimSum100MS1,
                MS1Averagine,
                CosineSimSum100Window1p5X,
                CosineSimSum100Window2X,
                TargetWindowLocation,
                IonMobilityDelta,
                IonMobilityDeltaAbs,
                IonMobilityPdAbs,
                Ms2IonMobilityWeightedDelta,
                Ms2IonMobilityWeightedDeltaAbs,
                Ms2IonMobilityApexDeltaAbsMean,
                Ms2IonMobilityMatchedIonFraction,
                Ms2IonMobilityMatchedIonFractionWeighted,
                Ms2IonMobilityMatchedTop3IonFraction,
                DiscriminantScore,
                MatrixZeroPercentage,
                DiscScore1stRunnerUpDiff,
                DiscScore2ndRunnerUpDiff,
                DiscScoresCount,
                DiscScoresMean,
                DiscScoresStDev,
                YIonSeriesMax,
                YIonSeriesCount,
                YIonSeriesMean,
                YIonSeriesStd,
                YIonSeriesTheoMax,
                YIonSeriesTheoCount,
                YIonSeriesTheoMean,
                YIonSeriesTheoStd,
                YIonSeriesMaxFoundToTheoFraction,
                BIonSeriesMax,
                BIonSeriesCount,
                BIonSeriesMean,
                BIonSeriesStd,
                BIonSeriesTheoMax,
                BIonSeriesTheoCount,
                BIonSeriesTheoMean,
                BIonSeriesTheoStd,
                MonoPreMonoRatio,
                IonsFoundFractionFull,
                CosineSimFullTheoXIonsFoundFractionFull,
                MzPPMMean,
                FoundB,
                FoundY,
                FoundPercent,

                MzPeakLengthsMean,
                MzPeakLengthsStd,
                MzPeakLengthsNorm1,
                MzPeakLengthsNorm2,
                MzPeakLengthsNorm3,//120
                MzPeakLengthsNorm4,
                MzPeakLengthsNorm5,
                MzPeakLengthsNorm6,
                MzPeakLengthsNorm7,
                MzPeakLengthsNorm8,
                MzPeakLengthsNorm9,
                MzPeakLengthsNorm10,
                MzPeakLengthsNorm11,
                MzPeakLengthsNorm12,

                MzPPMStd,

    			MzFoundOverCount650,
				MzFoundUnderCount650,
            };

    return nnFeatures;
}

Err DiscriminantScoretron::trainLDAClassifier(
        const QVector<QPair<FeaturesArrayTargets*, FeaturesArrayDecoys*>> &_targetDecoyCandidateScoresPair,
        int verbosity,
        QVector<float> *weights
        ) {

    ERR_INIT

    e = ErrorUtils::isNotEmpty(_targetDecoyCandidateScoresPair); ree;

    QElapsedTimer et;
    et.start();

    weights->clear();

    QVector<QPair<FeaturesArrayTargets*, FeaturesArrayDecoys*>> targetDecoyCandidateScoresPair = _targetDecoyCandidateScoresPair;
    // targetDecoyCandidateScoresPair.resize(
    //     std::max(targetDecoyCandidateScoresPair.size() / 2, std::min(50, _targetDecoyCandidateScoresPair.size()))
    //     ); ree;

    const QPair<QVector<FeaturesArrayTargets*>, QVector<FeaturesArrayDecoys*>> unzipped
                                                        = ParallelUtils::unZip(targetDecoyCandidateScoresPair);

    constexpr int kFixedLdaCovarianceTranches = 32;
    QVector<QVector<float>> A;
    QVector<float> b;
    e = ClassifierWeightsManager::buildDataClassifier2(
        unzipped.first,
        unzipped.second,
        &A,
        &b,
        kFixedLdaCovarianceTranches
        ); ree;

    e = ClassifierWeightsManager::fitWeights(
        A,
        b,
        weights
        ); ree;

    if (verbosity > 0) {
        qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed()) << "fit weights" << et.restart() << "mSec";
        qDebug() << "Weights:" << *weights;
        qDebug() << "b:" << b;
        for (const QVector<float> &v : A) {
            qDebug() << v;
        }
    }

    ERR_RETURN
}

namespace {

    QPair<Err, QVector<float>> applyWeightsLogic(
        const QVector<float> &weights,
        const QVector<FeaturesArray*> &featuresArray
        ) {

        ERR_INIT

        e = ErrorUtils::isNotEmpty(weights); rree;
        e = ErrorUtils::isNotEmpty(featuresArray); rree;

        QVector<float> discriminantScores;
        e = ClassifierWeightsManager::applyWeights(
            featuresArray,
            weights,
            &discriminantScores
        ); rree;

        e = ErrorUtils::isEqual(
            discriminantScores.size(),
            featuresArray.size()
            ); rree;

        return {e, discriminantScores};
    }

}//namespace
Err DiscriminantScoretron::applyWeights(
    const QVector<float>& weights,
    int threadCount,
    const QVector<FeaturesArray*> &featuresArray,
    QVector<float> *discriminantScores
    ) {

    ERR_INIT

    e = ErrorUtils::isNotEmpty(weights); ree;
    e = ErrorUtils::isNotEmpty(featuresArray); ree;

    const int n = featuresArray.size();
    if (threadCount == 1 || n < 4096) {
        const QPair<Err, QVector<float>> result = applyWeightsLogic(weights, featuresArray);
        e = result.first; ree;
        discriminantScores->append(result.second);
        ERR_RETURN
    }

    const int nCols = weights.size();
    const int baseOffset = discriminantScores->size();
    discriminantScores->resize(baseOffset + n);
    float *dst = discriminantScores->data() + baseOffset;
    FeaturesArray *const *src = featuresArray.constData();
    const float *wPtr = weights.constData();

    const int chunks = qBound(1, std::min(threadCount, ParallelUtils::globalThreadPoolThreadCount()), n);
    const int chunkSize = (n + chunks - 1) / chunks;
    std::vector<Err> chunkErrs(static_cast<size_t>(chunks), eNoError);
    QVector<QFuture<void>> futs;
    futs.reserve(chunks);
    for (int c = 0; c < chunks; ++c) {
        const int start = c * chunkSize;
        const int end = std::min(n, start + chunkSize);
        if (start >= end) break;
        futs.push_back(QtConcurrent::run([src, wPtr, dst, nCols, &chunkErrs, c, start, end]() {
            if (src[start] == nullptr || src[start]->size() != nCols) {
                chunkErrs[static_cast<size_t>(c)] = eValueError;
                return;
            }
            const int rows = end - start;
            Eigen::MatrixX<float> A(rows, nCols);
            for (int r = 0; r < rows; ++r) {
                const FeaturesArray *fa = src[start + r];
                if (fa == nullptr || fa->size() != nCols) {
                    chunkErrs[static_cast<size_t>(c)] = eValueError;
                    return;
                }
                const float *rowPtr = fa->constData();
                for (int j = 0; j < nCols; ++j) {
                    A.coeffRef(r, j) = rowPtr[j];
                }
            }
            Eigen::Map<const Eigen::VectorX<float>> x(wPtr, nCols);
            Eigen::Map<Eigen::VectorX<float>> b(dst + start, rows);
            b.noalias() = A * x;
        }));
    }
    for (auto &f : futs) f.waitForFinished();
    for (int c = 0; c < chunks; ++c) {
        e = chunkErrs[static_cast<size_t>(c)]; ree;
    }

    ERR_RETURN
}

QVector<float> DiscriminantScoretron::defaultWeights(const QVector<Features> &features) {

    CandidateScores cs;
    cs.initFeaturesArray();

    cs.featuresArray[CosineSimSum100GreaterThan80] = 1.0f;
    cs.featuresArray[CosineSimSum100Top12] = 1.0f;
    cs.featuresArray[CosineSimSpectrumOverTimeCubed] = 1.0f;
    // cs.featuresArray[KlDivSpectrumCubeRoot] = -1.0f;
    // cs.featuresArray[CosineSim100MS1] = 1.0f;
    // cs.featuresArray[CosineSimSpectrumStDev] = -1.0f;
    cs.featuresArray[ScanTimeDeltaAbs] = -0.5f / 60.0f;
    if (features.contains(IonMobilityDeltaAbs)) {
        cs.featuresArray[IonMobilityDeltaAbs] = -1.0f;
    }
    if (features.contains(IonMobilityPdAbs)) {
        cs.featuresArray[IonMobilityPdAbs] = -0.5f;
    }
    if (features.contains(Ms2IonMobilityWeightedDeltaAbs)) {
        cs.featuresArray[Ms2IonMobilityWeightedDeltaAbs] = -1.0f;
    }
    if (features.contains(Ms2IonMobilityApexDeltaAbsMean)) {
        cs.featuresArray[Ms2IonMobilityApexDeltaAbsMean] = -1.0f;
    }
    if (features.contains(Ms2IonMobilityMatchedIonFraction)) {
        cs.featuresArray[Ms2IonMobilityMatchedIonFraction] = 1.0f;
    }
    if (features.contains(Ms2IonMobilityRtApexAgreementFraction)) {
        cs.featuresArray[Ms2IonMobilityRtApexAgreementFraction] = 1.0f;
    }
    // cs.featuresArray[ShadowsCosineSimSum] = -1.0f;

    return CandidateScores::selectFeaturesArrayFeatures(cs.featuresArray, features);
}

namespace {

    QVector<QPair<FeaturesArrayTargets, FeaturesArrayDecoys>> extractFeaturesLogic(
        const QVector<Features> &features,
        const QVector<QPair<CandidateScoresTarget*, CandidateScoresDecoy*>> &pairs
        ) {

        QVector<QPair<FeaturesArrayTargets, FeaturesArrayDecoys>> output;
        for (const QPair<CandidateScoresTarget*, CandidateScoresDecoy*> &pr : pairs) {

            const FeaturesArray featuresArrayTarget = CandidateScores::selectFeaturesArrayFeatures(
                pr.first->featuresArray,
                features
                );

            const FeaturesArray featuresArrayDecoy = CandidateScores::selectFeaturesArrayFeatures(
               pr.second->featuresArray,
               features
               );

            output.push_back({featuresArrayTarget, featuresArrayDecoy});
        }

        return output;
    }


}//namespace
Err DiscriminantScoretron::convertScoreCandidatesToFeaturesArrays(
    const QVector<Features> &features,
    const QVector<QPair<CandidateScoresTarget*, CandidateScoresDecoy*>>& candidateScoresTargetVsDecoy,
    QVector<QPair<FeaturesArrayTargets, FeaturesArrayDecoys>> *featuresArrayTargetVsDecoy
    ) {

    ERR_INIT

    e = ErrorUtils::isNotEmpty(candidateScoresTargetVsDecoy); ree;

    const int n = candidateScoresTargetVsDecoy.size();
    featuresArrayTargetVsDecoy->resize(n);
    if (n < 4096) {
        for (int i = 0; i < n; ++i) {
            const auto &pr = candidateScoresTargetVsDecoy.at(i);
            (*featuresArrayTargetVsDecoy)[i] = {
                CandidateScores::selectFeaturesArrayFeatures(pr.first->featuresArray, features),
                CandidateScores::selectFeaturesArrayFeatures(pr.second->featuresArray, features)
            };
        }
        ERR_RETURN
    }

    const int chunks = qBound(1, ParallelUtils::globalThreadPoolThreadCount(), n);
    const int chunkSize = (n + chunks - 1) / chunks;
    QVector<QFuture<void>> futs;
    futs.reserve(chunks);
    const auto *src = candidateScoresTargetVsDecoy.constData();
    auto *dst = featuresArrayTargetVsDecoy->data();
    for (int c = 0; c < chunks; ++c) {
        const int start = c * chunkSize;
        const int end = std::min(n, start + chunkSize);
        if (start >= end) break;
        futs.push_back(QtConcurrent::run([src, dst, &features, start, end]() {
            for (int i = start; i < end; ++i) {
                dst[i].first = CandidateScores::selectFeaturesArrayFeatures(src[i].first->featuresArray, features);
                dst[i].second = CandidateScores::selectFeaturesArrayFeatures(src[i].second->featuresArray, features);
            }
        }));
    }
    for (auto &f : futs) f.waitForFinished();

    ERR_RETURN
}
