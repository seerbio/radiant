//
// Created by andrewnichols on 9/27/24.
//

#include "MsCalibratomaticSettertron.h"

#include "ErrorUtils.h"
#include "DiscriminantScoretron.h"
#include "FDRCLassifierNeuralNet.h"
#include "FragmentCompetition.h"
#include "InterferingCandidatesEliminatomatic.h"
#include "MsReaderPointerAcc.h"
#include "ObjectCSVWriters.h"
#include "ParallelUtils.h"
#include "PythiaDIAFFWorkflowSharedMethods.h"
#include "QValueSettertron.h"
#include "TurboXIC.h"

#include <cmath>

MsCalibratomaticSettertron::MsCalibratomaticSettertron()
: m_msReaderPointerAcc(nullptr)
, m_targetDecoyCandidatePairManager(nullptr)
, m_targetDecoyCandidatePairScoretron(nullptr)
, m_pythiaParameters(nullptr)
, m_batchCounter(0)
, m_excludeDecoys(false)
, m_fdrWeightedMean(0)
{}

Err MsCalibratomaticSettertron::init(
    const QVector<Features> &featuresCalibration,
    PythiaParameters *pythiaParameters,
    MsReaderPointerAcc *msReaderPointerAcc,
    TargetDecoyCandidatePairManager *targetDecoyCandidatePairManager,
    TargetDecoyCandidatePairScoretron2 *targetDecoyCandidatePairScoretron,
    bool excludeDecoys
    ) {

    ERR_INIT

    e = ErrorUtils::isTrue(msReaderPointerAcc->ptr->isInit()); ree;
    e = ErrorUtils::isTrue(targetDecoyCandidatePairManager->isInit()); ree;
    e = ErrorUtils::isTrue(pythiaParameters->isValid()); ree;
    e = ErrorUtils::isTrue(targetDecoyCandidatePairScoretron->isInit()); ree;
    e = ErrorUtils::isNotEmpty(featuresCalibration); ree;

    m_msReaderPointerAcc = msReaderPointerAcc;
    m_targetDecoyCandidatePairManager = targetDecoyCandidatePairManager;
    m_pythiaParameters = pythiaParameters;
    m_targetDecoyCandidatePairScoretron = targetDecoyCandidatePairScoretron;
    m_featuresCalibration = featuresCalibration;
    m_msCalibratomatic.setPythiaParameters(*pythiaParameters);

    e = m_targetDecoyCandidatePairManager->getTargetDecoyCandidatePairPointers(
        &m_targetDecoyPairPntrs
        ); ree

    m_excludeDecoys = excludeDecoys;

    ERR_RETURN
}

namespace {

    void appendIonMobilityStDevIfValid(
        const MsCalibratomatic &msCalibratomatic,
        QVector<float> *ionMobilityStDevs
        ) {
        if (ionMobilityStDevs == nullptr || !msCalibratomatic.isInitIM()) {
            return;
        }

        const float ionMobilityStDev = msCalibratomatic.ionMobilityStDev();
        if (ionMobilityStDev > 0.0f) {
            ionMobilityStDevs->push_back(ionMobilityStDev);
        }
    }

    void filterMs1CandidateRowsByCorr(QVector<CandidateScores*> *candidateScoresMS1Cal) {

        constexpr double cosineSimSumMS1Min = 0.9;
        const auto terminatorLogic = [cosineSimSumMS1Min](const CandidateScores *cs){
            const float cosineSim100MS1 = cs->featuresArray.isEmpty()
                ? 0.0f : cs->featuresArray[CosineSim100MS1];
            return cosineSim100MS1 <= cosineSimSumMS1Min;
        };

        const auto terminator = std::remove_if(
                candidateScoresMS1Cal->begin(),
                candidateScoresMS1Cal->end(),
                terminatorLogic
                );

        candidateScoresMS1Cal->erase(terminator, candidateScoresMS1Cal->end());
    }

}//namespace
Err MsCalibratomaticSettertron::buildCalibration(MsCalibratomatic *msCalibratomatic) {

    ERR_INIT

    e = ErrorUtils::isTrue(m_msReaderPointerAcc->ptr->isInit()); ree;
    e = ErrorUtils::isTrue(m_targetDecoyCandidatePairManager->isInit()); ree;
    e = ErrorUtils::isTrue(m_pythiaParameters->isValid()); ree;
    msCalibratomatic->setPythiaParameters(*m_pythiaParameters);
    e = ErrorUtils::isTrue(m_targetDecoyCandidatePairScoretron->isInit()); ree;

    const int numberOfTranches = calculateNumberOfTranches(m_pythiaParameters->verbosity);

    const QVector<MsScanInfo> uniqueMsScanInfos = m_msReaderPointerAcc->ptr->getUniqueTandemMsScanInfos();

    constexpr double calibrationScanInfoFraction = 0.10;
    constexpr int minUniqueScanInfosTrainingCount = 4;
    constexpr int maxUniqueScanInfosTrainingCount = 16;
    const int uniqueScanInfosTrainingCount = std::clamp(
        static_cast<int>(std::ceil(uniqueMsScanInfos.size() * calibrationScanInfoFraction)),
        minUniqueScanInfosTrainingCount,
        maxUniqueScanInfosTrainingCount
        );
    constexpr int offset = 0;
    QVector<MsScanInfo> uniqueMsScanInfosCalibration;
    if (m_msReaderPointerAcc->ptr->hasIonMobility() && uniqueMsScanInfos.size() > 0) {
        const int totalWins = uniqueMsScanInfos.size();
        const int targetWins = std::min(totalWins, std::max(8, uniqueScanInfosTrainingCount));
        uniqueMsScanInfosCalibration.reserve(targetWins);
        if (targetWins >= totalWins) {
            uniqueMsScanInfosCalibration = uniqueMsScanInfos;
        } else {
            for (int wi = 0; wi < targetWins; ++wi) {
                const int idx = static_cast<int>(std::llround(
                    static_cast<double>(wi) * (totalWins - 1) / (targetWins - 1)));
                uniqueMsScanInfosCalibration.push_back(uniqueMsScanInfos.at(idx));
            }
        }
    } else {
        e = PythiaDIAFFWorkflowSharedMethods::buildUniqueMsScanInfosForProcessing(
            uniqueMsScanInfos,
            uniqueScanInfosTrainingCount,
            offset,
            &uniqueMsScanInfosCalibration
            ); ree;
    }

    QMap<MzTargetKey, QMap<ScanNumber, ScanPoints*>> *diaTargetFramesPntrs
                                        = m_targetDecoyCandidatePairScoretron->diaTargetFrames();
    if (m_msReaderPointerAcc->useLazyLoading()) {
        e = PythiaDIAFFWorkflowSharedMethods::buildDiaTargetFrames(
            uniqueMsScanInfosCalibration,
            m_msReaderPointerAcc,
            &m_msCalibratomatic,
            &m_diaTargetFrames
            ); ree;
        for (auto it = m_diaTargetFrames.begin(); it != m_diaTargetFrames.end(); it++) {
            const MzTargetKey &mzTargetKey = it.key();
            QMap<ScanNumber, ScanPoints> &scanNumberVsScanPoints = it.value();
            for (auto itt = scanNumberVsScanPoints.begin(); itt != scanNumberVsScanPoints.end(); itt++) {
                m_diaTargetFramesPntrs[mzTargetKey].insert(itt.key(), &itt.value());
            }
        }
        *diaTargetFramesPntrs = m_diaTargetFramesPntrs;
        e = m_targetDecoyCandidatePairScoretron->buildMzTargetKeyVsMsFrames(); ree;
    }

    QMap<MzTargetKey, TurboXIC*> mzTargetKeyVsTurboXicPntrs;
    e = PythiaDIAFFWorkflowSharedMethods::buildMzTargetKeyVsTurboXicPntrs(
        uniqueMsScanInfosCalibration,
        m_msReaderPointerAcc->ptr->getScanNumberVsScanTime(),
        diaTargetFramesPntrs,
        &mzTargetKeyVsTurboXicPntrs
        ); ree;

    QVector<QVector<TargetDecoyCandidatePair*>> targetDecoyCandidatePointersTranched;
    e = ParallelUtils::trancheVectorForParallelization(
            m_targetDecoyPairPntrs,
            numberOfTranches,
            &targetDecoyCandidatePointersTranched
            ); ree;

    for (const QVector<TargetDecoyCandidatePair*> &tdcp : targetDecoyCandidatePointersTranched) {

        QElapsedTimer etBatch;
        etBatch.start();

        QVector<TargetDecoyCandidatePair*> targetDecoyCandidatePairsBatch = m_targetDecoyCandidatePairsTopScores;
        targetDecoyCandidatePairsBatch.append(tdcp);

        QMap<MzTargetKey, QVector<TargetDecoyCandidatePair*>> mzTargetKeyVsTargetDecoyCandidatePointers;
        e = PythiaDIAFFWorkflowSharedMethods::buildUniqueInfoScanKeyVsTargetDecoyCandidatePointers(
                targetDecoyCandidatePairsBatch,
                *m_pythiaParameters,
                uniqueMsScanInfosCalibration,
                &m_msCalibratomatic,
                &mzTargetKeyVsTargetDecoyCandidatePointers
                ); ree;

        constexpr int topNMS2IonsCalibration = 6;

        constexpr bool useTopNIntegrationsParameter = false;

        m_weights = m_weights.isEmpty()
                  ? DiscriminantScoretron::defaultWeights(m_featuresCalibration)
                  : m_weights;

        constexpr int splitter = 2;
        const int threadCount = uniqueMsScanInfos.size() < m_pythiaParameters->threadCount
                      ? std::min(uniqueMsScanInfos.size() * splitter, m_pythiaParameters->threadCount)
                      : m_pythiaParameters->threadCount;

        constexpr float minPeakCountCalibration = 4.9;
        m_candidateScorePairs.clear();
        e = m_targetDecoyCandidatePairScoretron->scoreTargetDecoyPairs(
                m_featuresCalibration,
                topNMS2IonsCalibration,
                m_msCalibratomatic,
                minPeakCountCalibration,
                threadCount,
                useTopNIntegrationsParameter,
                mzTargetKeyVsTurboXicPntrs,
                m_weights,
                &mzTargetKeyVsTargetDecoyCandidatePointers,
                &m_candidateScorePairs
                ); ree

        QVector<CandidateScores*> candidateScoresVecBatchPntrs;
        QMap<int, int> fdrVsCounts;
        QVector<float> weights;
        e = PythiaDIAFFWorkflowSharedMethods::processBatch(
            m_featuresCalibration,
            m_candidateScorePairs,
            *m_pythiaParameters,
            &candidateScoresVecBatchPntrs,
            &fdrVsCounts,
            &weights,
            false
            ); ree;

        constexpr int fdrKey = 5;
        constexpr int fdrKeyMassCalMS2 = 2;
        constexpr int fdrKeyMassCalMS1 = 5;

        if (constexpr int minFDRCountForWeightsUpdate = 100; fdrVsCounts.value(fdrKey) >= minFDRCountForWeightsUpdate) {
            m_weights = weights;
        }

        const int rtAnchorCount = fdrVsCounts.value(fdrKeyMassCalMS2) >= 200
            ? fdrVsCounts.value(fdrKeyMassCalMS2)
            : fdrVsCounts.value(fdrKey);
        e = honeIRTAndMassCalibration(
            &candidateScoresVecBatchPntrs,
            rtAnchorCount,
            fdrVsCounts.value(fdrKeyMassCalMS2)
            ); ree;

        m_scanTimeStDevs.push_back(m_msCalibratomatic.scanTimeStDev());
        appendIonMobilityStDevIfValid(m_msCalibratomatic, &m_ionMobilityStDevs);
        m_ms2PPMStDevs.push_back(m_msCalibratomatic.mzStDevMS2());

        QString fdrString;
        e = FDRCLassifierNeuralNet::outPutFDRCounts(fdrVsCounts, &fdrString); ree;
        m_fdrWeightedMean = PythiaDIAFFWorkflowSharedMethods::weightedFDRMean(fdrVsCounts);

        ++m_batchCounter;
        if (m_pythiaParameters->verbosity >= 0) {
            qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed())
                    << "Processed batch" << m_batchCounter
                    << "of"
                    << targetDecoyCandidatePointersTranched.size()
                    << etBatch.elapsed()
                    << "mSec"
                    << qPrintable(fdrString)
                    << "FDR Weighted Mean"
                    << m_fdrWeightedMean;
        }

        if (m_pythiaParameters->optimizeMode) {
            continue;
        }

        if (fdrVsCounts.value(fdrKey) > m_pythiaParameters->calibrationTrainingVolume
            || &tdcp == targetDecoyCandidatePointersTranched.cend() - 1
            ) {

            constexpr int fdrKey50PercentFDR = 50;
            candidateScoresVecBatchPntrs.resize(std::min(candidateScoresVecBatchPntrs.size(), fdrVsCounts.value(fdrKey50PercentFDR)));

            QVector<CandidateScores*> candidateScoresVecBatchPntrsRecal = candidateScoresVecBatchPntrs;
            candidateScoresVecBatchPntrsRecal.resize(std::min(candidateScoresVecBatchPntrsRecal.size(), fdrVsCounts.value(fdrKeyMassCalMS2)));
            if (candidateScoresVecBatchPntrsRecal.isEmpty()) {
                candidateScoresVecBatchPntrsRecal = candidateScoresVecBatchPntrs;
                candidateScoresVecBatchPntrsRecal.resize(std::min(candidateScoresVecBatchPntrsRecal.size(), fdrVsCounts.value(fdrKey)));
            }

            if (candidateScoresVecBatchPntrsRecal.isEmpty()) {
                for (TurboXIC* turboXic : mzTargetKeyVsTurboXicPntrs) {delete turboXic;}
                rrr(eValueError);
            }

            QVector<MsCalibarationReaderRow> msCalibrationReaderRows;
            e = PythiaDIAFFWorkflowSharedMethods::buildMsCalibrationReaderRows(
                    MSLevelEnum::MS2,
                    candidateScoresVecBatchPntrsRecal,
                    m_pythiaParameters->verbosity,
                    &msCalibrationReaderRows
                    ); ree;

            e = m_msCalibratomatic.setMassCalibrationCoeffs(
                msCalibrationReaderRows,
                MSLevelEnum::MS2
                ); ree;
            e = m_msCalibratomatic.setCalibrationCoeffsUsingAllMeans(); ree;

            m_scanTimeStDevs.push_back(m_msCalibratomatic.scanTimeStDev());
            appendIonMobilityStDevIfValid(m_msCalibratomatic, &m_ionMobilityStDevs);
            m_ms2PPMStDevs.push_back(m_msCalibratomatic.mzStDevMS2());

            e = setMsCalibratomaticMetrics(); ree;

            if (!m_msReaderPointerAcc->useLazyLoading()) {
                e = recalibrateMzVals(
                        MSLevelEnum::MS2,
                        m_targetDecoyCandidatePairScoretron->diaTargetFrames(),
                        m_targetDecoyCandidatePairScoretron->ms1ScanNumberVsScanPoints()
                        ); ree;
            }

            candidateScoresVecBatchPntrsRecal = candidateScoresVecBatchPntrs;
            candidateScoresVecBatchPntrsRecal.resize(std::min(candidateScoresVecBatchPntrsRecal.size(), fdrVsCounts.value(fdrKeyMassCalMS1)));
            filterMs1CandidateRowsByCorr(&candidateScoresVecBatchPntrsRecal);
            constexpr int recalibrationPointCountMinMS1 = 400;

            if (m_pythiaParameters->verbosity > 0) {
                qDebug()<< qPrintable(S_GLOBAL_TIMER.elapsed())
                    << candidateScoresVecBatchPntrsRecal.size()
                    << "found for MS1 Recalibration";
            }

            if (candidateScoresVecBatchPntrsRecal.size() < recalibrationPointCountMinMS1) {

                if (m_pythiaParameters->verbosity > 0) {
                    qWarning() << qPrintable(S_GLOBAL_TIMER.elapsed())
                        << "Skipping MS1 recalibration.  Not enough points found";
                }

                for (TurboXIC* turboXic : mzTargetKeyVsTurboXicPntrs) {delete turboXic;}

                *msCalibratomatic = m_msCalibratomatic;
                m_targetDecoyCandidatePairsTopScores.clear();
                m_entered.clear();
                m_candidateScorePairs.clear();
                ERR_RETURN
            }

            QVector<MsCalibarationReaderRow> msCalibrationReaderRowsMS1;
            e = PythiaDIAFFWorkflowSharedMethods::buildMsCalibrationReaderRows(
                    MSLevelEnum::MS1,
                    candidateScoresVecBatchPntrsRecal,
                    m_pythiaParameters->verbosity,
                    &msCalibrationReaderRowsMS1
                    ); ree;

            if (msCalibrationReaderRowsMS1.size() < recalibrationPointCountMinMS1) {
                for (TurboXIC* turboXic : mzTargetKeyVsTurboXicPntrs) {delete turboXic;}
                *msCalibratomatic = m_msCalibratomatic;
                m_targetDecoyCandidatePairsTopScores.clear();
                m_entered.clear();
                m_candidateScorePairs.clear();
                ERR_RETURN
            }

            e = m_msCalibratomatic.setMassCalibrationCoeffs(
                msCalibrationReaderRowsMS1,
                MSLevelEnum::MS1
                ); ree;

            // MS1 scan points are not recalibrated here, so their TurboXIC
            // index does not need to be rebuilt after updating the coefficients.

            break;
        }

    }

    for (TurboXIC* turboXic : mzTargetKeyVsTurboXicPntrs) {delete turboXic;}

    m_targetDecoyCandidatePairsTopScores.clear();
    m_entered.clear();
    m_candidateScorePairs.clear();
    *msCalibratomatic = m_msCalibratomatic;
    ERR_RETURN
}

int MsCalibratomaticSettertron::batchCounter() const {
    return m_batchCounter;
}

double MsCalibratomaticSettertron::fdrWeightedMean() {
    return m_fdrWeightedMean;
}

int MsCalibratomaticSettertron::calculateNumberOfTranches(int verbosity) const {

    const auto sizePerTranche = static_cast<double>(m_pythiaParameters->trancheSizeMax);
    const int numberOfTranches = std::max(static_cast<int>(m_targetDecoyPairPntrs.size() / sizePerTranche), 1);

    if (verbosity > 0) {
        qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed())
                 << "Number of tranches for calibration:" << numberOfTranches
                 << "target count:" << m_targetDecoyPairPntrs.size()
                 << "sizePerTranche:" << static_cast<int>(sizePerTranche);
    }

    return numberOfTranches;
}


Err MsCalibratomaticSettertron::selectCalibrationCandidates(
    QVector<CandidateScores*> *candidates,
    int topNCandidates,
    QVector<CandidateScores*> *selected) const {
    ERR_INIT
    candidates->removeAll(nullptr);
    PythiaDIAFFWorkflowSharedMethods::sortCandidatePointersDiscScoreDesc(candidates);
    constexpr int minTrainingCountTranche = 50;
    // Never grow the list with null padding, including when competition is off.
    *selected = candidates->mid(
        0, std::min(candidates->size(), std::max(minTrainingCountTranche, topNCandidates)));
    const int before = selected->size();
    e = FragmentCompetition::removeCompetingCandidates(
        m_pythiaParameters->competitionEnabled, selected); ree;
    if (m_pythiaParameters->verbosity > 0) {
        qDebug() << "Fragment competition before calibration"
                 << "enabled" << m_pythiaParameters->competitionEnabled
                 << "candidate_rows" << before << "->" << selected->size();
    }
    ERR_RETURN
}

Err MsCalibratomaticSettertron::honeIRTAndMassCalibration(
    QVector<CandidateScores*> *candidateScoresVecScoredPntrs,
    int topNCandidates,
    int topCandidatesMass
    ) {

    ERR_INIT

    e = ErrorUtils::isFalse(candidateScoresVecScoredPntrs->isEmpty()); ree;
    QVector<CandidateScores*> candidateScoresVecBatchPntrsResized;
    e = selectCalibrationCandidates(
        candidateScoresVecScoredPntrs, topNCandidates, &candidateScoresVecBatchPntrsResized); ree;

    if (candidateScoresVecBatchPntrsResized.isEmpty()) {
        ERR_RETURN
    }

    QVector<MsCalibarationReaderRow> msCalibrationReaderRows;
    e = PythiaDIAFFWorkflowSharedMethods::buildMsCalibrationReaderRows(
            MSLevelEnum::MS2,
            candidateScoresVecBatchPntrsResized,
            m_pythiaParameters->verbosity,
            &msCalibrationReaderRows
            ); ree;

    QVector<CandidateScores*> candidateScoresVecBatchPntrsTargets;
    candidateScoresVecBatchPntrsTargets.reserve(candidateScoresVecBatchPntrsResized.size());
    std::copy_if(
            candidateScoresVecBatchPntrsResized.cbegin(),
            candidateScoresVecBatchPntrsResized.cend(),
            std::back_inserter(candidateScoresVecBatchPntrsTargets),
            [](const CandidateScores *cs) {
                return !cs->isDecoy;
            }
            );

    QVector<MsCalibarationReaderRow> msCalibrationReaderRowsTargets;
    e = PythiaDIAFFWorkflowSharedMethods::buildMsCalibrationReaderRows(
            MSLevelEnum::MS2,
            candidateScoresVecBatchPntrsTargets,
            m_pythiaParameters->verbosity,
            &msCalibrationReaderRowsTargets
            ); ree;

    if (m_pythiaParameters->verbosity > 0) {
        qDebug() << "Using" << msCalibrationReaderRowsTargets.size()
                 << "target rows for RT/IM calibration; excluded"
                 << msCalibrationReaderRows.size() - msCalibrationReaderRowsTargets.size()
                 << "decoy rows";
    }

    for (const CandidateScores *cs : candidateScoresVecBatchPntrsResized) {

        if (m_entered.value(cs->targetDecoyCandidatePair) ) {
            continue;
        }

        if (m_excludeDecoys) {
            if (cs->isDecoy) {
                continue;
            }
        }

        m_targetDecoyCandidatePairsTopScores.push_back(cs->targetDecoyCandidatePair);
        m_entered.insert(cs->targetDecoyCandidatePair, true);
    }

    e = m_msCalibratomatic.buildRTMapper(msCalibrationReaderRowsTargets); ree;
    if (m_msReaderPointerAcc->ptr->hasIonMobility()) {
        e = m_msCalibratomatic.buildIMMapper(msCalibrationReaderRowsTargets); ree;
    }

    if (m_pythiaParameters->verbosity > 0) {
        qDebug() << "----- scanTimeWindowStDev x" << m_pythiaParameters->scanTimeWindowStDevs
                 <<":" << m_msCalibratomatic.scanTimeStDev(m_pythiaParameters->scanTimeWindowStDevs)
                 << "seconds";
    }

    constexpr int ms2MassRecalCountMin = 200;
    if (topCandidatesMass > ms2MassRecalCountMin) {

        msCalibrationReaderRows.resize(std::min(msCalibrationReaderRows.size(), topCandidatesMass));

        e = m_msCalibratomatic.setMassCalibrationCoeffs(
            msCalibrationReaderRows,
            MSLevelEnum::MS2
            ); ree;
    }

    ERR_RETURN
}
Err MsCalibratomaticSettertron::setMsCalibratomaticMetrics() {

    ERR_INIT

    constexpr int minVecSize = 3;
    const double defaultIonMobilityToleranceOneOverK0
        = m_pythiaParameters->timsTargetedMs2IonMobilityWindow;
    std::sort(m_scanTimeStDevs.begin(), m_scanTimeStDevs.end());
    if (m_scanTimeStDevs.size() >= minVecSize) {
        m_scanTimeStDevs.pop_front();
        m_scanTimeStDevs.pop_back();
    }

    std::sort(m_ms2PPMStDevs.begin(), m_ms2PPMStDevs.end());
    if (m_ms2PPMStDevs.size() >= minVecSize) {
        m_ms2PPMStDevs.pop_front();
        m_ms2PPMStDevs.pop_back();
    }

    if (m_pythiaParameters->verbosity >= 0) {
        qDebug()
        << qPrintable(S_GLOBAL_TIMER.elapsed())
        << "ScanTimeWindow Mean|Median|Min"
        << MathUtils::mean(m_scanTimeStDevs)
        << MathUtils::median(m_scanTimeStDevs)
        << *std::min({m_scanTimeStDevs.begin(), m_scanTimeStDevs.end()})
        << "seconds";

        qDebug()
        << qPrintable(S_GLOBAL_TIMER.elapsed())
        << "Ms2 ppm Mean|Median"
        << MathUtils::mean(m_ms2PPMStDevs)
        << MathUtils::median(m_ms2PPMStDevs);
    }

    if (m_msReaderPointerAcc->ptr->hasIonMobility()) {
        QVector<float> validIonMobilityStDevs = m_ionMobilityStDevs;
        std::sort(validIonMobilityStDevs.begin(), validIonMobilityStDevs.end());
        if (validIonMobilityStDevs.size() >= minVecSize) {
            validIonMobilityStDevs.pop_front();
            validIonMobilityStDevs.pop_back();
        }

        if (!validIonMobilityStDevs.isEmpty()) {
            if (m_pythiaParameters->verbosity >= 0) {
                qDebug()
                << qPrintable(S_GLOBAL_TIMER.elapsed())
                << "IonMobilityWindow Mean|Median|Min"
                << MathUtils::mean(validIonMobilityStDevs)
                << MathUtils::median(validIonMobilityStDevs)
                << *std::min({validIonMobilityStDevs.begin(), validIonMobilityStDevs.end()});
            }

            m_msCalibratomatic.setIonMobilityStDev(validIonMobilityStDevs.front());
        } else if (m_pythiaParameters->verbosity >= 0) {
            qDebug()
            << qPrintable(S_GLOBAL_TIMER.elapsed())
            << "IonMobilityWindow calibration unavailable; using fallback width"
            << defaultIonMobilityToleranceOneOverK0
            << "1/K0";
        }
    }

    m_msCalibratomatic.setScanTimeStDev(m_scanTimeStDevs.front());
    m_msCalibratomatic.setMzStDevMS2(MathUtils::mean(m_ms2PPMStDevs));

    ERR_RETURN
}

namespace {

    Err recalibrationLogic(
        const MsCalibratomatic &msCalibratomatic,
        const QMap<ScanNumber, ScanPoints*> &scanPoints
        ) {

        ERR_INIT

        e = ErrorUtils::isTrue(msCalibratomatic.isInitCalMS2()); ree;
        e = ErrorUtils::isFalse(scanPoints.isEmpty()); ree;

        e = msCalibratomatic.recalibrateScanPoints(
            MSLevelEnum::MS2,
            scanPoints
            ); ree;

        ERR_RETURN
    }

}//namespace
Err MsCalibratomaticSettertron::recalibrateMzVals(
        const MSLevelEnum &msLevel,
        QMap<MzTargetKey, QMap<ScanNumber, ScanPoints*>> *diaTargetFrames,
        QMap<ScanNumber, ScanPoints> *scanNumberVsScanTimeMS1
        ) const {

    ERR_INIT

    e = ErrorUtils::isTrue(m_msCalibratomatic.isInitCalMS2() || m_msCalibratomatic.isInitCalMS1()); ree;
    e = ErrorUtils::isFalse(diaTargetFrames->isEmpty()); ree;

	// e = ErrorUtils::isFalse(scanNumberVsScanTimeMS1->isEmpty()); ree;

    QElapsedTimer et;
    et.start();

    if (msLevel == MSLevelEnum::MS2) {

#define RECAL_PARALLEL
#ifdef RECAL_PARALLEL
        const auto reCalBinder = std::bind(
                recalibrationLogic,
                m_msCalibratomatic,
                std::placeholders::_1
        );

        const QList<QMap<ScanNumber, ScanPoints*>> &tandemPointsVec = diaTargetFrames->values();

        QFuture<Err> futures = QtConcurrent::mapped(
                tandemPointsVec,
                reCalBinder
        );
        futures.waitForFinished();

        for (const Err &err: futures) {
            e = err; ree;
        }
#else
        const QList<MzTargetKey> &diaTargetFrameKeys = diaTargetFrames->keys();
        for (const MzTargetKey &k: diaTargetFrameKeys) {
            e = recalibrationLogic(m_msCalibratomatic, diaTargetFrames[k]); ree;
        }
#endif
    }

    if (msLevel == MSLevelEnum::MS1) {
        qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed()) << "Recalibrating MS1 mz vals frame";
        e = m_msCalibratomatic.recalibrateScanPoints(
            MSLevelEnum::MS1,
            scanNumberVsScanTimeMS1
            ); ree;
    }

    if (m_pythiaParameters->verbosity > 0) {
        qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed()) << "Points recalibrated in" << et.elapsed() << "mSec";
    }

    ERR_RETURN
}
