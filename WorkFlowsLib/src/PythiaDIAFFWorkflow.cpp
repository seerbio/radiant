//
// Created by anichols on 2/28/23.
//

#include "PythiaDIAFFWorkflow.h"

#include "CandidateScores.h"
#include "ClassifierWeightsManager.h"
#include "Deconvolvotron.h"
#include "DiscriminantScoretron.h"
#include "EigenUtils.h"
#include "FastaReader.h"
#include "FDRCLassifierNeuralNet.h"
#include "FragLibReader.h"
#include "IdLevelQValueAnnotator.h"
#include "FragmentCompetition.h"
#include "PythiaDIAFFWorkflowAlgos/MsCalibratomaticSettertron.h"
#include "MsReaderPointerAcc.h"
#include "PostNeuralNetCompetition.h"
#include "NeuralNetFeatureTransforms.h"
#include "NeuralNetFamilyFolds.h"
#include "PythiaDIAFFWorkflowAlgos/OptimizeMassAccuracyPPMSettertron.h"
#include "ParallelUtils.h"
#include "PeptideStringWithMods.h"
#include "QuanTransitionRefinertron.h"
#include "QValueSettertron.h"
#include "SequenceSubstringSearchomatic.h"
#include "TargetDecoyCandidatePair.h"
#include "TurboXIC.h"

#include <QElapsedTimer>
#include <QFile>
#include <QFileInfo>
#include <QScopedValueRollback>
#include <QSet>
#include <QTextStream>
#include <QThreadPool>
#include <QtConcurrent/QtConcurrent>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <vector>
#ifdef __GLIBC__
#include <malloc.h>
#endif

#include "PythiaDIAFFWorkflowAlgos/PythiaDIAFFWorkflowSharedMethods.h"


PythiaDIAFFWorkflow::PythiaDIAFFWorkflow()
: m_minTopNMs2Ions(6)
, m_minTrainingCountTranche(50)
, m_calibratomaticFeatures(DiscriminantScoretron::featuresCalibration())
, m_ppmOptimizationFeatures(DiscriminantScoretron::featuresOptimization())
, m_neuralNetFeatures(DiscriminantScoretron::featuresNeuralNetwork())
{}

PythiaDIAFFWorkflow::~PythiaDIAFFWorkflow() = default;

Err PythiaDIAFFWorkflow::init(
        const PythiaParameters &pythiaParameters,
        const QString &fragLibUri,
        const QString &fastaUri,
        const QString &outputFolderPath
        ) {

    ERR_INIT

    e = ErrorUtils::isTrue(pythiaParameters.isValid()); ree;
    e = ErrorUtils::fileExists(fragLibUri); ree;

    if (!fastaUri.isEmpty()) {
        e = ErrorUtils::fileExists(fastaUri); ree;
        m_fastaUri = fastaUri;
    }

    ParallelUtils::printSystemDetails();

    m_pythiaParameters = pythiaParameters;

/***** DEV OVERRIDES *****/
// #define DEV_OVERRIDES
#ifdef DEV_OVERRIDES
    // m_pythiaParameters.useLazyLoading = true;
    // m_pythiaParameters.ms2ExtractionWidthPPMOverride = 10;
    // m_pythiaParameters.peakCenter = 4;
    // m_pythiaParameters.writePythiaDIA = false;
    m_pythiaParameters.reannotate = true;
	m_pythiaParameters.baggingSize = 10;
	m_pythiaParameters.epochs = 12;
	// m_pythiaParameters.parallelNeuralNets = true;
		// m_pythiaParameters.nodesFraction = 0.5;
    // m_pythiaParameters.baggingSize = 4;
    // m_pythiaParameters.threadCount = 8;
    // m_pythiaParameters.shortReport = true;
    // m_pythiaParameters.calibrationTrainingVolume = 100000;
    // m_pythiaParameters.ionsSharedToReject = 4;
    // m_pythiaParameters.filterLengthIntegration = 7;
    // m_pythiaParameters.maxAnchorColumnIndex = 6;
    // m_pythiaParameters.minMs2FragCount = 2;
    // m_pythiaParameters.stopThresholdFractionMS2 = 0.65;
    // m_pythiaParameters.calibrationTrainingVolume = 1000;

    qDebug() << "ACHTUNG!!! TURN OVERRIDES OFF IN PRODUCTION!!!!";
    qDebug() << "ACHTUNG!!! TURN OVERRIDES OFF IN PRODUCTION!!!!";
    qDebug() << "ACHTUNG!!! TURN OVERRIDES OFF IN PRODUCTION!!!!";
    qDebug() << "ACHTUNG!!! TURN OVERRIDES OFF IN PRODUCTION!!!!";
    qDebug() << "ACHTUNG!!! TURN OVERRIDES OFF IN PRODUCTION!!!!";
    qDebug() << "ACHTUNG!!! TURN OVERRIDES OFF IN PRODUCTION!!!!";
#endif
/**************************/

    m_fragLibUri = fragLibUri;
    m_outputFolderPath = outputFolderPath;
    m_pythiaParameters.print();

    qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed()) << "Reading library";

    e = FragLibReader::getFragLibReaderRows(
            m_fragLibUri,
            m_pythiaParameters.useAlternativeDecoys,
            &m_fragLibReaderRows
            ); ree;

    qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed()) << "Finished reading library";

    e = m_targetDecoyCandidatePairManager.init(
            m_pythiaParameters,
            &m_fragLibReaderRows
            ); ree;

    e = m_targetDecoyCandidatePairManager.getTargetDecoyCandidatePairPointers(&m_targetDecoyPairPntrs); ree //TODO HERHHERHEHREH

    ERR_RETURN
}

namespace {

    Err filterScoredCandidatesForNeuralNet(
            int minMs2FragCount,
            int neuralNetCandidateLimit,
            bool stratifyByTargetKey,
            QVector<CandidateScores*> *candidateScoresTargetsAndDecoys
            ) {

        ERR_INIT

        e = ErrorUtils::isFalse(candidateScoresTargetsAndDecoys->isEmpty()); ree;

        const auto terminatorLogic = [minMs2FragCount](CandidateScores *cs) {
            const float cosineSimSum100 = cs->featuresArray.isEmpty()
                ? 0.0f : cs->featuresArray[CosineSimSum100];
            return cosineSimSum100 < static_cast<float>(minMs2FragCount);
        };
        const auto terminator = std::remove_if(
        	candidateScoresTargetsAndDecoys->begin(),
        	candidateScoresTargetsAndDecoys->end(),
        	terminatorLogic
        	);
        candidateScoresTargetsAndDecoys->erase(terminator, candidateScoresTargetsAndDecoys->end());

        PythiaDIAFFWorkflowSharedMethods::sortCandidatePointersDiscScoreDesc(candidateScoresTargetsAndDecoys);

    	e = QValueSettertron::setQValueForCandidates(
			QValueSettertron::QValueScoreType::DiscriminantScore,
			candidateScoresTargetsAndDecoys
			); ree;

    	QMap<int, int> fdrVsCount;
    	e = FDRCLassifierNeuralNet::outputFDRResults(
			*candidateScoresTargetsAndDecoys,
			true,
			&fdrVsCount
    		); ree;

    	constexpr int fdrTrainingThresholdInt = 50;
    	const int minTrainingVol = std::min(neuralNetCandidateLimit, candidateScoresTargetsAndDecoys->size());
        const int targetTrainingVol = std::max(fdrVsCount.value(fdrTrainingThresholdInt), minTrainingVol);

        if (stratifyByTargetKey && targetTrainingVol < candidateScoresTargetsAndDecoys->size()) {
            QMap<MzTargetKey, QVector<CandidateScores*>> targetKeyVsCandidateScores;
            for (CandidateScores *candidateScores : *candidateScoresTargetsAndDecoys) {
                if (candidateScores == nullptr) {
                    continue;
                }
                targetKeyVsCandidateScores[candidateScores->targetKey].push_back(candidateScores);
            }

            QVector<CandidateScores*> candidateScoresStratified;
            candidateScoresStratified.reserve(targetTrainingVol);
            bool appended = true;
            int rank = 0;
            while (candidateScoresStratified.size() < targetTrainingVol && appended) {
                appended = false;
                for (auto it = targetKeyVsCandidateScores.begin();
                     it != targetKeyVsCandidateScores.end() && candidateScoresStratified.size() < targetTrainingVol;
                     ++it) {
                    if (rank >= it.value().size()) {
                        continue;
                    }

                    candidateScoresStratified.push_back(it.value().at(rank));
                    appended = true;
                }
                ++rank;
            }

            qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed())
                     << "Ion-mobility neural-net candidate pool stratified by target key"
                     << "initial_rows" << candidateScoresTargetsAndDecoys->size()
                     << "selected_rows" << candidateScoresStratified.size()
                     << "target_keys" << targetKeyVsCandidateScores.size()
                     << "target_rows" << targetTrainingVol;
            *candidateScoresTargetsAndDecoys = candidateScoresStratified;
        }
        else {
            candidateScoresTargetsAndDecoys->resize(targetTrainingVol);
        }

        std::mt19937 rng(S_GLOBAL_SETTINGS.NUMBER_OF_THE_BEAST);

        constexpr int shuffleCount = 3;
        for (int i = 0; i < shuffleCount; i++) {
            std::shuffle(
                    candidateScoresTargetsAndDecoys->begin(),
                    candidateScoresTargetsAndDecoys->end(),
                    rng
            );
        }

        ERR_RETURN
    }

    Err populateAltIdTargetKeysLogic(const QVector<CandidateScores*> &candidateScoreses) {

        ERR_INIT

        e = ErrorUtils::isNotEmpty(candidateScoreses); ree;

        const auto featureValue = [](const CandidateScores *cs, Features feature) {
            return cs->featuresArray.isEmpty() ? 0.0f : cs->featuresArray[feature];
        };

        for (CandidateScores *csOG : candidateScoreses) {

            if (csOG->featuresArray.isEmpty()) {
                continue;
            }

            for (const CandidateScores *csAlt : candidateScoreses) {

                if (csOG == csAlt) {
                    continue;
                }

                if (csOG->targetKey == csAlt->targetKey) {
                    csOG->featuresArray[AltTargetKeyIdDiscScoreChargeOG_alt]
                                        = ((csOG->featuresArray[CosineSimSum100] * csOG->featuresArray[CosineSimSpectrumOverTimeCubed] * csOG->featuresArray[CosineSim100MS1])
                                            - (featureValue(csAlt, CosineSimSum100)  * featureValue(csAlt, CosineSimSpectrumOverTimeCubed)  * featureValue(csAlt, CosineSim100MS1)))
                                        / csOG->featuresArray[CosineSimSum100];
                    csOG->featuresArray[DiscriminantScore] = csOG->discriminantScore;
                    continue;
                }

                switch (csAlt->targetDecoyCandidatePair->charge()) {
                case 1:
                    if (!csAlt->isDecoy) {
                        csOG->featuresArray[AltTargetKeyIdDiscScoreChargeOG_alt]
                                            = ((csOG->featuresArray[CosineSimSum100] * csOG->featuresArray[CosineSimSpectrumOverTimeCubed] * csOG->featuresArray[CosineSim100MS1])
                                                - (featureValue(csAlt, CosineSimSum100)  * featureValue(csAlt, CosineSimSpectrumOverTimeCubed)  * featureValue(csAlt, CosineSim100MS1)))
                                            / csOG->featuresArray[CosineSimSum100];
                        csOG->featuresArray[AltTargetKeyIdTimeDeltaCharge1_1] = std::abs((csOG->scanTime - csAlt->scanTime) / csOG->scanTime);
                        break;
                    }
                    csOG->featuresArray[AltTargetKeyIdDiscScoreChargeOG_alt]
                                        = ((csOG->featuresArray[CosineSimSum100] * csOG->featuresArray[CosineSimSpectrumOverTimeCubed] * csOG->featuresArray[CosineSim100MS1])
                                            - (featureValue(csAlt, CosineSimSum100)  * featureValue(csAlt, CosineSimSpectrumOverTimeCubed)  * featureValue(csAlt, CosineSim100MS1)))
                                        / csOG->featuresArray[CosineSimSum100];
                    break;

                case 2:
                    if (!csAlt->isDecoy) {
                        csOG->featuresArray[AltTargetKeyIdDiscScoreChargeOG_alt]
                                            = ((csOG->featuresArray[CosineSimSum100] * csOG->featuresArray[CosineSimSpectrumOverTimeCubed] * csOG->featuresArray[CosineSim100MS1])
                                                - (featureValue(csAlt, CosineSimSum100)  * featureValue(csAlt, CosineSimSpectrumOverTimeCubed)  * featureValue(csAlt, CosineSim100MS1)))
                                            / csOG->featuresArray[CosineSimSum100];
                        csOG->featuresArray[AltTargetKeyIdTimeDeltaCharge2_1] = std::abs((csOG->scanTime - csAlt->scanTime) / csOG->scanTime);
                        break;
                    }
                    csOG->featuresArray[AltTargetKeyIdDiscScoreChargeOG_alt]
                                        = ((csOG->featuresArray[CosineSimSum100] * csOG->featuresArray[CosineSimSpectrumOverTimeCubed] * csOG->featuresArray[CosineSim100MS1])
                                            - (featureValue(csAlt, CosineSimSum100)  * featureValue(csAlt, CosineSimSpectrumOverTimeCubed)  * featureValue(csAlt, CosineSim100MS1)))
                                        / csOG->featuresArray[CosineSimSum100];
                    break;

                case 3:
                    if (!csAlt->isDecoy) {
                        csOG->featuresArray[AltTargetKeyIdDiscScoreChargeOG_alt]
                                            = ((csOG->featuresArray[CosineSimSum100] * csOG->featuresArray[CosineSimSpectrumOverTimeCubed] * csOG->featuresArray[CosineSim100MS1])
                                                - (featureValue(csAlt, CosineSimSum100)  * featureValue(csAlt, CosineSimSpectrumOverTimeCubed)  * featureValue(csAlt, CosineSim100MS1)))
                                            / csOG->featuresArray[CosineSimSum100];
                        csOG->featuresArray[AltTargetKeyIdTimeDeltaCharge3_1] = std::abs((csOG->scanTime - csAlt->scanTime) / csOG->scanTime);
                        break;
                    }
                    csOG->featuresArray[AltTargetKeyIdDiscScoreChargeOG_alt]
                                        = ((csOG->featuresArray[CosineSimSum100] * csOG->featuresArray[CosineSimSpectrumOverTimeCubed] * csOG->featuresArray[CosineSim100MS1])
                                            - (featureValue(csAlt, CosineSimSum100)  * featureValue(csAlt, CosineSimSpectrumOverTimeCubed)  * featureValue(csAlt, CosineSim100MS1)))
                                        / csOG->featuresArray[CosineSimSum100];
                    break;

                case 4:
                    if (!csAlt->isDecoy) {
                        csOG->featuresArray[AltTargetKeyIdDiscScoreChargeOG_alt]
                                            = ((csOG->featuresArray[CosineSimSum100] * csOG->featuresArray[CosineSimSpectrumOverTimeCubed] * csOG->featuresArray[CosineSim100MS1])
                                                - (featureValue(csAlt, CosineSimSum100)  * featureValue(csAlt, CosineSimSpectrumOverTimeCubed)  * featureValue(csAlt, CosineSim100MS1)))
                                            / csOG->featuresArray[CosineSimSum100];
                        csOG->featuresArray[AltTargetKeyIdTimeDeltaCharge4_1] = std::abs((csOG->scanTime - csAlt->scanTime) / csOG->scanTime);
                        break;
                    }
                    csOG->featuresArray[AltTargetKeyIdDiscScoreChargeOG_alt]
                                        = ((csOG->featuresArray[CosineSimSum100] * csOG->featuresArray[CosineSimSpectrumOverTimeCubed] * csOG->featuresArray[CosineSim100MS1])
                                            - (featureValue(csAlt, CosineSimSum100)  * featureValue(csAlt, CosineSimSpectrumOverTimeCubed)  * featureValue(csAlt, CosineSim100MS1)))
                                        / csOG->featuresArray[CosineSimSum100];
                    break;

                    default:
                        rrr(eValueError);
                }
            }
        }

        ERR_RETURN
    }

    Err populateAltIdTargetKeys(
        QVector<CandidateScores*> *candidateScoresPntrs
        ) {

        ERR_INIT

        e = ErrorUtils::isFalse(candidateScoresPntrs->isEmpty()); ree;

        PythiaDIAFFWorkflowSharedMethods::sortCandidatePointersDiscScoreDesc(candidateScoresPntrs);

        QHash<PeptideStringWithMods, QVector<CandidateScores*>> pepStrWModsVsCandScoresEntries;
        pepStrWModsVsCandScoresEntries.reserve(candidateScoresPntrs->size() / 2 + 1);
        for (CandidateScores *cs : *candidateScoresPntrs) {
            pepStrWModsVsCandScoresEntries[cs->targetDecoyCandidatePair->peptideStringWithMods()].push_back(cs);
        }

        QVector<const QVector<CandidateScores*>*> groups;
        groups.reserve(pepStrWModsVsCandScoresEntries.size());
        for (auto it = pepStrWModsVsCandScoresEntries.constBegin(); it != pepStrWModsVsCandScoresEntries.constEnd(); ++it) {
            if (it.value().size() > 1) {
                groups.push_back(&it.value());
            }
        }

        const int ng = groups.size();
        if (ng < 2048) {
            for (const QVector<CandidateScores*> *group : groups) {
                e = populateAltIdTargetKeysLogic(*group); ree;
            }
        } else {
            const int chunks = std::min(ng, ParallelUtils::globalThreadPoolThreadCount());
            const int chunkSize = (ng + chunks - 1) / chunks;
            QVector<QFuture<Err>> futures;
            futures.reserve(chunks);
            for (int c = 0; c < chunks; ++c) {
                const int start = c * chunkSize;
                const int end = std::min(ng, start + chunkSize);
                if (start >= end) break;
                futures.push_back(QtConcurrent::run([&groups, start, end]() -> Err {
                    for (int i = start; i < end; ++i) {
                        const Err err = populateAltIdTargetKeysLogic(*groups.at(i));
                        if (err != eNoError) return err;
                    }
                    return eNoError;
                }));
            }
            for (auto &future : futures) {
                const Err err = future.result();
                if (err != eNoError && e == eNoError) e = err;
            }
            ree;
        }

        ERR_RETURN
    }

    Err writePythiaDIA(
        const QVector<CandidateScores*> &candidateScoresPntrs,
        bool writeShortReport,
        const QString &outputFolderPath,
        const QString &msDataFilePath,
        bool includeIonMobility
        ) {
        ERR_INIT

        // Match ParquetReader::write: an empty result set is an error.
        e = ErrorUtils::isNotEmpty(candidateScoresPntrs); ree;

        QString resultsFilePath = msDataFilePath + S_GLOBAL_SETTINGS.DOT_RADIANT_DIA_FILE_EXTENSION;
        if (!outputFolderPath.isEmpty()) {
            const QFileInfo fileInfo(resultsFilePath);
            resultsFilePath = outputFolderPath + fileInfo.fileName();
        }

        if (writeShortReport) {
            const int n = candidateScoresPntrs.size();
            QVector<CandidateScoresReaderRowTrunc> candidateScoreReaderRows(n);
            const int chunks = std::min(n, ParallelUtils::globalThreadPoolThreadCount());
            const int chunkSize = std::max(1, (n + chunks - 1) / chunks);
            QVector<QFuture<void>> futs;
            futs.reserve(chunks);
            for (int c = 0; c < chunks; ++c) {
                const int start = c * chunkSize;
                const int end = std::min(n, start + chunkSize);
                if (start >= end) break;
                futs.push_back(QtConcurrent::run([&candidateScoresPntrs, &candidateScoreReaderRows, includeIonMobility, start, end]() {
                    for (int i = start; i < end; ++i) {
                        candidateScoreReaderRows[i] = CandidateScoresReaderRowTrunc::buildCandidateScoresReaderRow(
                            candidateScoresPntrs.at(i), includeIonMobility);
                    }
                }));
            }
            for (auto &f : futs) f.waitForFinished();
            e = ParquetReader::write(candidateScoreReaderRows, resultsFilePath); ree;
            ERR_RETURN
        }

        using namespace CandidateScoresReaderRowNamespace;
        const int n = candidateScoresPntrs.size();
        const std::size_t un = static_cast<std::size_t>(n);

        // Precompute per-row ms2Searched (12 floats), ionLabels (12 strings) & decoy-mutated peptide string in parallel.
        std::vector<std::array<float, 12>> mzSearchedRows(un);
        std::vector<std::array<std::string, 12>> ionLabelRows(un);
        std::vector<std::string> pepWithModsUtf8(un);
        {
            const int chunks = std::min(n, ParallelUtils::globalThreadPoolThreadCount());
            const int chunkSize = std::max(1, (n + chunks - 1) / chunks);
            QVector<QFuture<void>> futs;
            futs.reserve(chunks);
            for (int c = 0; c < chunks; ++c) {
                const int start = c * chunkSize;
                const int end = std::min(n, start + chunkSize);
                if (start >= end) break;
                futs.push_back(QtConcurrent::run([&candidateScoresPntrs, &mzSearchedRows, &ionLabelRows, &pepWithModsUtf8, start, end]() {
                    for (int i = start; i < end; ++i) {
                        const CandidateScores *cs = candidateScoresPntrs.at(i);
                        auto &arr = mzSearchedRows[static_cast<std::size_t>(i)];
                        arr.fill(-1.0f);
                        auto &labels = ionLabelRows[static_cast<std::size_t>(i)];
                        const QVector<MS2Ion> ms2Ions = cs->isDecoy
                            ? cs->targetDecoyCandidatePair->ms2IonsDecoy()
                            : cs->targetDecoyCandidatePair->ms2IonsTarget();
                        const int lim = std::min(12, ms2Ions.size());
                        for (int k = 0; k < lim; ++k) {
                            arr[static_cast<std::size_t>(k)] = ms2Ions.at(k).mz;
                        }
                        if (cs->ionLabels.size() >= 12) {
                            for (int k = 0; k < 12; ++k) {
                                const QByteArray label = cs->ionLabels.at(k).toUtf8();
                                labels[static_cast<std::size_t>(k)].assign(
                                    label.constData(), static_cast<std::size_t>(label.size()));
                            }
                        } else {
                            for (const MS2Ion &ms2Ion : ms2Ions) {
                                if (ms2Ion.rank >= 0 && ms2Ion.rank < 12) {
                                    const QByteArray label = ms2Ion.ionLabel.toUtf8();
                                    labels[static_cast<std::size_t>(ms2Ion.rank)].assign(
                                        label.constData(), static_cast<std::size_t>(label.size()));
                                }
                            }
                        }
                        const PeptideStringWithMods origin = cs->targetDecoyCandidatePair->peptideStringWithMods();
                        const QString reported = cs->isDecoy
                            ? AminoAcids::mutatePenultimatePeptideResidues(origin)
                            : origin;
                        const QByteArray u = reported.toUtf8();
                        pepWithModsUtf8[static_cast<std::size_t>(i)].assign(u.constData(), static_cast<std::size_t>(u.size()));
                    }
                }));
            }
            for (auto &f : futs) f.waitForFinished();
        }

        // Define feature-indexed float columns matching CandidateScoresReaderRow::map()
        struct FeatColSpec { QString name; Features feat; bool imOnly; };
        const std::vector<FeatColSpec> featCols = {
            {COS_SIM_SUM_100, CosineSimSum100, false},
            {COS_SIM_SUM_100_GREATER_80, CosineSimSum100GreaterThan80, false},
            {ALL_MAX_IND_CNT, AllignedMaxIndexesCount, false},
            {COS_SIM_SUM_MS1_100, CosineSim100MS1, false},
            {COS_SIM_SPEC_CUBED, CosineSimSpectrumCubed, false},
            {KL_DIV_SPEC_CUBE_RT, KlDivSpectrumCubeRoot, false},
            {COS_SIM_SUM_45, CosineSimSum45, false},
            {COS_SIM_SUM_TOP_6, CosineSimSumTop, false},
            {COS_SIM_SUM_BOTTOM_6, CosineSimSumBottom, false},
            {TOP_BOTTOM_RATIO, TopBottomRatio, false},
            {TOP_BOTTOME_RATIO_NORM, TopBottomRatioNorm, false},
            {CHARGE, Charge, false},
            {MASS, Mass, false},
            {SCAN_TIME_DELTA, ScanTimeDelta, false},
            {SCAN_TIME_PD, ScanTimePd, false},
            {SCAN_ION_CNT, ScanIonCount, false},
            {MZ_NORM, MzNorm, false},
            {KL_DIV_SPEC, KlDivSpectrum, false},
            {COSINE_SIM_SPEC, CosineSimSpectrum, false},
            {COSINE_SIM_SUM_MS1_45, CosineSim45MS1, false},
            {COSINE_SIM_SUM_MS1_PRE_MONO, CosineSim100MS1PreMono, false},
            {COSINE_SIM_SUM_MS1_ISO_1, CosineSim100MS1Iso1, false},
            {COSINE_SIM_SUM_MS1_ISO_2, CosineSim100MS1Iso2, false},
            {PEP_LEN_NORM, PeptideLengthNorm, false},
            {SCAN_TIME_PRED, ScanTimePredicted, false},
            {THEO_FRAG_CNT, TheoFragmentCount, false},
            {TOT_INT_LOG, TotalIntensityLog, false},
            {PEAK_RATIO_1, PeakShapeRatio1, false},
            {PEAK_RATIO_2, PeakShapeRatio2, false},
            {PEAK_RATIO_3, PeakShapeRatio3, false},
            {SHADOW_COSINE_SIM_SUM, ShadowsCosineSimSum, false},
            {IRT_PRED, IRTPredicted, false},
            {ION_MOBILITY_DELTA, IonMobilityDelta, true},
            {ION_MOBILITY_DELTA_ABS, IonMobilityDeltaAbs, true},
            {ION_MOBILITY_PD_ABS, IonMobilityPdAbs, true},
            {MS2_ION_MOBILITY_WEIGHTED_DELTA, Ms2IonMobilityWeightedDelta, true},
            {MS2_ION_MOBILITY_WEIGHTED_DELTA_ABS, Ms2IonMobilityWeightedDeltaAbs, true},
            {MS2_ION_MOBILITY_APEX_DELTA_ABS_MEAN, Ms2IonMobilityApexDeltaAbsMean, true},
            {MS2_ION_MOBILITY_APEX_DELTA_ABS_STDEV, Ms2IonMobilityApexDeltaAbsStDev, true},
            {MS2_ION_MOBILITY_MATCHED_ION_FRACTION, Ms2IonMobilityMatchedIonFraction, true},
            {MS2_ION_MOBILITY_MATCHED_ION_FRACTION_WEIGHTED, Ms2IonMobilityMatchedIonFractionWeighted, true},
            {MS2_ION_MOBILITY_MATCHED_TOP3_ION_FRACTION, Ms2IonMobilityMatchedTop3IonFraction, true},
            {MS2_ION_MOBILITY_FWHM_MEAN, Ms2IonMobilityFwhmMean, true},
            {MS2_ION_MOBILITY_FWHM_STDEV, Ms2IonMobilityFwhmStDev, true},
            {COS_SIM_ANCH_1, CosineSimToAnchor1, false}, {COS_SIM_ANCH_2, CosineSimToAnchor2, false},
            {COS_SIM_ANCH_3, CosineSimToAnchor3, false}, {COS_SIM_ANCH_4, CosineSimToAnchor4, false},
            {COS_SIM_ANCH_5, CosineSimToAnchor5, false}, {COS_SIM_ANCH_6, CosineSimToAnchor6, false},
            {COS_SIM_ANCH_7, CosineSimToAnchor7, false}, {COS_SIM_ANCH_8, CosineSimToAnchor8, false},
            {COS_SIM_ANCH_9, CosineSimToAnchor9, false}, {COS_SIM_ANCH_10, CosineSimToAnchor10, false},
            {COS_SIM_ANCH_11, CosineSimToAnchor11, false}, {COS_SIM_ANCH_12, CosineSimToAnchor12, false},
            {MZ_FND_MEAN_1, MzFoundMean1, false}, {MZ_FND_MEAN_2, MzFoundMean2, false},
            {MZ_FND_MEAN_3, MzFoundMean3, false}, {MZ_FND_MEAN_4, MzFoundMean4, false},
            {MZ_FND_MEAN_5, MzFoundMean5, false}, {MZ_FND_MEAN_6, MzFoundMean6, false},
            {MZ_FND_MEAN_7, MzFoundMean7, false}, {MZ_FND_MEAN_8, MzFoundMean8, false},
            {MZ_FND_MEAN_9, MzFoundMean9, false}, {MZ_FND_MEAN_10, MzFoundMean10, false},
            {MZ_FND_MEAN_11, MzFoundMean11, false}, {MZ_FND_MEAN_12, MzFoundMean12, false},
            {AA_A, AminoAcidCountA, false}, {AA_C, AminoAcidCountC, false}, {AA_D, AminoAcidCountD, false},
            {AA_E, AminoAcidCountE, false}, {AA_F, AminoAcidCountF, false}, {AA_G, AminoAcidCountG, false},
            {AA_H, AminoAcidCountH, false}, {AA_I, AminoAcidCountI, false}, {AA_K, AminoAcidCountK, false},
            {AA_L, AminoAcidCountL, false}, {AA_M, AminoAcidCountM, false}, {AA_N, AminoAcidCountN, false},
            {AA_P, AminoAcidCountP, false}, {AA_Q, AminoAcidCountQ, false}, {AA_R, AminoAcidCountR, false},
            {AA_S, AminoAcidCountS, false}, {AA_T, AminoAcidCountT, false}, {AA_V, AminoAcidCountV, false},
            {AA_W, AminoAcidCountW, false}, {AA_Y, AminoAcidCountY, false}, {AA_B, AminoAcidCountB, false},
            {AA_J, AminoAcidCountJ, false}, {AA_O, AminoAcidCountO, false}, {AA_U, AminoAcidCountU, false},
            {AA_X, AminoAcidCountX, false}, {AA_Z, AminoAcidCountZ, false},
            {MZ_FND_STDEV_1, MzFoundStDev1, false}, {MZ_FND_STDEV_2, MzFoundStDev2, false},
            {MZ_FND_STDEV_3, MzFoundStDev3, false}, {MZ_FND_STDEV_4, MzFoundStDev4, false},
            {MZ_FND_STDEV_5, MzFoundStDev5, false}, {MZ_FND_STDEV_6, MzFoundStDev6, false},
            {ALT_TARG_ID_DISC_SCORE_CHRG_OG_ALT, AltTargetKeyIdDiscScoreChargeOG_alt, false},
            {ALT_TARG_ID_DISC_SCORE_CHRG1_1, AltTargetKeyIdDiscScoreCharge1_1, false},
            {ALT_TARG_ID_DISC_SCORE_CHRG1_2, AltTargetKeyIdDiscScoreCharge1_2, false},
            {ALT_TARG_ID_DISC_SCORE_CHRG2_1, AltTargetKeyIdDiscScoreCharge2_1, false},
            {ALT_TARG_ID_DISC_SCORE_CHRG2_2, AltTargetKeyIdDiscScoreCharge2_2, false},
            {ALT_TARG_ID_DISC_SCORE_CHRG3_1, AltTargetKeyIdDiscScoreCharge3_1, false},
            {ALT_TARG_ID_DISC_SCORE_CHRG3_2, AltTargetKeyIdDiscScoreCharge3_2, false},
            {ALT_TARG_ID_DISC_SCORE_CHRG4_1, AltTargetKeyIdDiscScoreCharge4_1, false},
            {ALT_TARG_ID_DISC_SCORE_CHRG4_2, AltTargetKeyIdDiscScoreCharge4_2, false},
            {ALT_TARG_ID_TIME_DELTA_CHRG1_1, AltTargetKeyIdTimeDeltaCharge1_1, false},
            {ALT_TARG_ID_TIME_DELTA_CHRG2_1, AltTargetKeyIdTimeDeltaCharge2_1, false},
            {ALT_TARG_ID_TIME_DELTA_CHRG3_1, AltTargetKeyIdTimeDeltaCharge3_1, false},
            {ALT_TARG_ID_TIME_DELTA_CHRG4_1, AltTargetKeyIdTimeDeltaCharge4_1, false},
            {MS1_MZ_MEAN_FND_100, Ms1MzMeanFound100, false},
            {MS1_MZ_MEAN_FND_45, Ms1MzMeanFound45, false},
            {MS1_MZ_MEAN_FND_PRE_MONO, Ms1MzMeanFoundPreMono, false},
            {MS1_MZ_MEAN_FND_ISO1, Ms1MzMeanFoundIso1, false},
            {MS1_MZ_MEAN_FND_ISO2, Ms1MzMeanFoundIso2, false},
            {MS1_MZ_MEAN_FND_100_PPM, Ms1MzMeanFound100PPM, false},
            {MS1_MZ_MEAN_FND_45_PPM, Ms1MzMeanFound45PPM, false},
            {MS1_MZ_MEAN_FND_PRE_MONO_PPM, Ms1MzMeanFoundPreMonoPPM, false},
            {MS1_MZ_MEAN_FND_ISO_1_PPM, Ms1MzMeanFoundIso1PPM, false},
            {MS1_MZ_MEAN_FND_ISO_2_PPM, Ms1MzMeanFoundIso2PPM, false},
            {MS1_MZ_MEAN_FND_100_STD, Ms1MzStDevFound100, false},
            {MS1_MZ_MEAN_FND_45_STD, Ms1MzStDevFound45, false},
            {MS1_MZ_MEAN_FND_PRE_MONO_STD, Ms1MzStDevFoundPreMono, false},
            {MS1_MZ_MEAN_FND_ISO_1_STD, Ms1MzStDevFoundIso1, false},
            {MS1_MZ_MEAN_FND_ISO_2_STD, Ms1MzStDevFoundIso2, false},
            {MS1_INTZ_FND_100, Ms1IntensityFound100, false},
            {MS1_INTZ_FND_APEX_100_IM, Ms1IntensityFoundApex100IM, true},
            {MS1_INTZ_FND_45, Ms1IntensityFound45, false},
            {MS1_INTZ_FND_PRE_MONO, Ms1IntensityFoundPreMono, false},
            {MS1_INTZ_FND_ISO_1, Ms1IntensityFoundIso1, false},
            {MS1_INTZ_FND_ISO_2, Ms1IntensityFoundIso2, false},
            {COS_SIM_SPEC_TIME, CosineSimSpectrumOverTime, false},
            {COS_SIM_SPEC_TIME_CUBED, CosineSimSpectrumOverTimeCubed, false},
            {COS_SIM_SPEC_STDEV, CosineSimSpectrumStDev, false},
            {COS_SIM_SUM100_MS1, CosineSimSum100MS1, false},
            {MS1_AVERAGINE, MS1Averagine, false},
            {COS_SIM_SUM100_WIN_1p5X, CosineSimSum100Window1p5X, false},
            {COS_SIM_SUM100_WIN_2X, CosineSimSum100Window2X, false},
            {TOT_INTENSITY_PEAK_HEIGHTS, TotalIntensityPeakHeights, false},
            {TARGET_WINDOW_LOCATION, TargetWindowLocation, false},
        };

        std::vector<ParquetTypedColumn> columns;
        columns.reserve(212);

        std::vector<std::function<void(ParquetTypedColumn *)>> builders;
        builders.reserve(212);

        auto addCol = [&](const QString &name, ParquetTypedColumn::Kind kind, std::function<void(ParquetTypedColumn *)> fn) {
            ParquetTypedColumn col;
            col.name = name;
            col.kind = kind;
            columns.push_back(std::move(col));
            builders.push_back(std::move(fn));
        };

        for (const FeatColSpec &spec : featCols) {
            if (spec.imOnly && !includeIonMobility) continue;
            const Features f = spec.feat;
            addCol(spec.name, ParquetTypedColumn::Kind::Float32, [&candidateScoresPntrs, un, f](ParquetTypedColumn *col) {
                col->floatVals.resize(un);
                for (std::size_t i = 0; i < un; ++i) {
                    col->floatVals[i] = candidateScoresPntrs.at(static_cast<int>(i))->featuresArray[f];
                }
            });
        }

        // IntensityFoundMax1..12, MzSearched1..12, IonLabel1..12
        const QString intNames[12] = {INTS_FND_MAX_1, INTS_FND_MAX_2, INTS_FND_MAX_3, INTS_FND_MAX_4,
            INTS_FND_MAX_5, INTS_FND_MAX_6, INTS_FND_MAX_7, INTS_FND_MAX_8,
            INTS_FND_MAX_9, INTS_FND_MAX_10, INTS_FND_MAX_11, INTS_FND_MAX_12};
        const QString mzNames[12] = {MZ_SEARCHED_1, MZ_SEARCHED_2, MZ_SEARCHED_3, MZ_SEARCHED_4,
            MZ_SEARCHED_5, MZ_SEARCHED_6, MZ_SEARCHED_7, MZ_SEARCHED_8,
            MZ_SEARCHED_9, MZ_SEARCHED_10, MZ_SEARCHED_11, MZ_SEARCHED_12};
        const QString lblNames[12] = {ION_LABEL_1, ION_LABEL_2, ION_LABEL_3, ION_LABEL_4,
            ION_LABEL_5, ION_LABEL_6, ION_LABEL_7, ION_LABEL_8,
            ION_LABEL_9, ION_LABEL_10, ION_LABEL_11, ION_LABEL_12};

        for (int k = 0; k < 12; ++k) {
            addCol(intNames[k], ParquetTypedColumn::Kind::Float32, [&candidateScoresPntrs, un, k](ParquetTypedColumn *col) {
                col->floatVals.resize(un);
                for (std::size_t i = 0; i < un; ++i) {
                    col->floatVals[i] = candidateScoresPntrs.at(static_cast<int>(i))->integrations.at(k);
                }
            });
            addCol(mzNames[k], ParquetTypedColumn::Kind::Float32, [&mzSearchedRows, un, k](ParquetTypedColumn *col) {
                col->floatVals.resize(un);
                for (std::size_t i = 0; i < un; ++i) {
                    col->floatVals[i] = mzSearchedRows[i][static_cast<std::size_t>(k)];
                }
            });
            addCol(lblNames[k], ParquetTypedColumn::Kind::Utf8, [&ionLabelRows, un, k](ParquetTypedColumn *col) {
                col->stringVals.resize(un);
                for (std::size_t i = 0; i < un; ++i) {
                    col->stringVals[i] = std::move(ionLabelRows[i][static_cast<std::size_t>(k)]);
                }
            });
        }

        // Scalar float columns
        addCol(IRT_EMP, ParquetTypedColumn::Kind::Float32, [&candidateScoresPntrs, un](ParquetTypedColumn *col) {
            col->floatVals.resize(un);
            for (std::size_t i = 0; i < un; ++i) col->floatVals[i] = candidateScoresPntrs.at(static_cast<int>(i))->empiricalIRT;
        });
        addCol(SCAN_TIME, ParquetTypedColumn::Kind::Float32, [&candidateScoresPntrs, un](ParquetTypedColumn *col) {
            col->floatVals.resize(un);
            for (std::size_t i = 0; i < un; ++i) col->floatVals[i] = candidateScoresPntrs.at(static_cast<int>(i))->scanTime;
        });
        addCol(SCAN_TIME_START, ParquetTypedColumn::Kind::Float32, [&candidateScoresPntrs, un](ParquetTypedColumn *col) {
            col->floatVals.resize(un);
            for (std::size_t i = 0; i < un; ++i) col->floatVals[i] = candidateScoresPntrs.at(static_cast<int>(i))->scanTimeStart;
        });
        addCol(SCAN_TIME_END, ParquetTypedColumn::Kind::Float32, [&candidateScoresPntrs, un](ParquetTypedColumn *col) {
            col->floatVals.resize(un);
            for (std::size_t i = 0; i < un; ++i) col->floatVals[i] = candidateScoresPntrs.at(static_cast<int>(i))->scanTimeEnd;
        });
        addCol(TOT_INTENSITY_RAW, ParquetTypedColumn::Kind::Float32, [&candidateScoresPntrs, un](ParquetTypedColumn *col) {
            col->floatVals.resize(un);
            for (std::size_t i = 0; i < un; ++i) {
                const auto &integ = candidateScoresPntrs.at(static_cast<int>(i))->integrations;
                col->floatVals[i] = std::accumulate(integ.begin(), integ.end(), 0.0f);
            }
        });

        // Scalar double columns
        addCol(CLASS_SCR, ParquetTypedColumn::Kind::Float64, [&candidateScoresPntrs, un](ParquetTypedColumn *col) {
            col->doubleVals.resize(un);
            for (std::size_t i = 0; i < un; ++i) col->doubleVals[i] = candidateScoresPntrs.at(static_cast<int>(i))->classifierScore;
        });
        addCol(DISC_SCR, ParquetTypedColumn::Kind::Float64, [&candidateScoresPntrs, un](ParquetTypedColumn *col) {
            col->doubleVals.resize(un);
            for (std::size_t i = 0; i < un; ++i) col->doubleVals[i] = candidateScoresPntrs.at(static_cast<int>(i))->discriminantScore;
        });
        addCol(Q_VAL, ParquetTypedColumn::Kind::Float64, [&candidateScoresPntrs, un](ParquetTypedColumn *col) {
            col->doubleVals.resize(un);
            for (std::size_t i = 0; i < un; ++i) col->doubleVals[i] = candidateScoresPntrs.at(static_cast<int>(i))->qValue;
        });
        addCol(DECOY_RATIO, ParquetTypedColumn::Kind::Float64, [&candidateScoresPntrs, un](ParquetTypedColumn *col) {
            col->doubleVals.resize(un);
            for (std::size_t i = 0; i < un; ++i) col->doubleVals[i] = candidateScoresPntrs.at(static_cast<int>(i))->decoyRatio;
        });
        addCol(PRECURSOR_Q_VAL, ParquetTypedColumn::Kind::Float64, [&candidateScoresPntrs, un](ParquetTypedColumn *col) {
            col->doubleVals.resize(un);
            for (std::size_t i = 0; i < un; ++i) col->doubleVals[i] = candidateScoresPntrs.at(static_cast<int>(i))->precursorQValue;
        });
        addCol(PEPTIDE_Q_VAL, ParquetTypedColumn::Kind::Float64, [&candidateScoresPntrs, un](ParquetTypedColumn *col) {
            col->doubleVals.resize(un);
            for (std::size_t i = 0; i < un; ++i) col->doubleVals[i] = candidateScoresPntrs.at(static_cast<int>(i))->peptideQValue;
        });
        addCol(PROTEIN_Q_VAL, ParquetTypedColumn::Kind::Float64, [&candidateScoresPntrs, un](ParquetTypedColumn *col) {
            col->doubleVals.resize(un);
            for (std::size_t i = 0; i < un; ++i) col->doubleVals[i] = candidateScoresPntrs.at(static_cast<int>(i))->proteinQValue;
        });

        // Scalar int64 columns
        addCol(IS_DECOY, ParquetTypedColumn::Kind::Int64, [&candidateScoresPntrs, un](ParquetTypedColumn *col) {
            col->int64Vals.resize(un);
            for (std::size_t i = 0; i < un; ++i) {
                const CandidateScores *cs = candidateScoresPntrs.at(static_cast<int>(i));
                col->int64Vals[i] = (cs->targetDecoyCandidatePair->isDecoy() || cs->isDecoy) ? 1 : 0;
            }
        });
        addCol(SCAN_NUM, ParquetTypedColumn::Kind::Int64, [&candidateScoresPntrs, un](ParquetTypedColumn *col) {
            col->int64Vals.resize(un);
            for (std::size_t i = 0; i < un; ++i) col->int64Vals[i] = candidateScoresPntrs.at(static_cast<int>(i))->scanNumber;
        });
        addCol(CLASS_FOLD, ParquetTypedColumn::Kind::Int64, [&candidateScoresPntrs, un](ParquetTypedColumn *col) {
            col->int64Vals.resize(un);
            for (std::size_t i = 0; i < un; ++i) col->int64Vals[i] = candidateScoresPntrs.at(static_cast<int>(i))->classifierFold;
        });
        addCol(IS_BEST_PRECURSOR_CANDIDATE, ParquetTypedColumn::Kind::Int64, [&candidateScoresPntrs, un](ParquetTypedColumn *col) {
            col->int64Vals.resize(un);
            for (std::size_t i = 0; i < un; ++i) col->int64Vals[i] = candidateScoresPntrs.at(static_cast<int>(i))->isBestPrecursorCandidate;
        });
        addCol(IS_BEST_PEPTIDE_CANDIDATE, ParquetTypedColumn::Kind::Int64, [&candidateScoresPntrs, un](ParquetTypedColumn *col) {
            col->int64Vals.resize(un);
            for (std::size_t i = 0; i < un; ++i) col->int64Vals[i] = candidateScoresPntrs.at(static_cast<int>(i))->isBestPeptideCandidate;
        });
        addCol(IS_BEST_PROTEIN_CANDIDATE, ParquetTypedColumn::Kind::Int64, [&candidateScoresPntrs, un](ParquetTypedColumn *col) {
            col->int64Vals.resize(un);
            for (std::size_t i = 0; i < un; ++i) col->int64Vals[i] = candidateScoresPntrs.at(static_cast<int>(i))->isBestProteinCandidate;
        });

        // Scalar string columns
        addCol(TARG_KEY, ParquetTypedColumn::Kind::Utf8, [&candidateScoresPntrs, un](ParquetTypedColumn *col) {
            col->stringVals.resize(un);
            for (std::size_t i = 0; i < un; ++i) {
                const QByteArray u = candidateScoresPntrs.at(static_cast<int>(i))->targetKey.toUtf8();
                col->stringVals[i].assign(u.constData(), static_cast<std::size_t>(u.size()));
            }
        });
        addCol(PEP_STR_W_MODS, ParquetTypedColumn::Kind::Utf8, [&pepWithModsUtf8](ParquetTypedColumn *col) {
            col->stringVals = std::move(pepWithModsUtf8);
        });
        addCol(PEP_STR_W_MODS_DECOY_OG, ParquetTypedColumn::Kind::Utf8, [&candidateScoresPntrs, un](ParquetTypedColumn *col) {
            col->stringVals.resize(un);
            for (std::size_t i = 0; i < un; ++i) {
                const QByteArray u = candidateScoresPntrs.at(static_cast<int>(i))->targetDecoyCandidatePair->peptideStringWithMods().toUtf8();
                col->stringVals[i].assign(u.constData(), static_cast<std::size_t>(u.size()));
            }
        });
        addCol(PROT_GRP, ParquetTypedColumn::Kind::Utf8, [&candidateScoresPntrs, un](ParquetTypedColumn *col) {
            col->stringVals.resize(un);
            for (std::size_t i = 0; i < un; ++i) {
                const QByteArray u = candidateScoresPntrs.at(static_cast<int>(i))->proteinGroup.toUtf8();
                col->stringVals[i].assign(u.constData(), static_cast<std::size_t>(u.size()));
            }
        });

        if (includeIonMobility) {
            addCol(IIM_EMP, ParquetTypedColumn::Kind::Float32, [&candidateScoresPntrs, un](ParquetTypedColumn *col) {
                col->floatVals.resize(un);
                for (std::size_t i = 0; i < un; ++i) col->floatVals[i] = candidateScoresPntrs.at(static_cast<int>(i))->empiricalIIM;
            });
            addCol(ION_MOBILITY_LIBRARY, ParquetTypedColumn::Kind::Float32, [&candidateScoresPntrs, un](ParquetTypedColumn *col) {
                col->floatVals.resize(un);
                for (std::size_t i = 0; i < un; ++i) col->floatVals[i] = candidateScoresPntrs.at(static_cast<int>(i))->targetDecoyCandidatePair->iIM();
            });
            addCol(ION_MOBILITY_FOUND, ParquetTypedColumn::Kind::Float32, [&candidateScoresPntrs, un](ParquetTypedColumn *col) {
                col->floatVals.resize(un);
                for (std::size_t i = 0; i < un; ++i) col->floatVals[i] = candidateScoresPntrs.at(static_cast<int>(i))->imDriftTime;
            });
            addCol(ION_MOBILITY_INDEX, ParquetTypedColumn::Kind::Int64, [&candidateScoresPntrs, un](ParquetTypedColumn *col) {
                col->int64Vals.resize(un);
                for (std::size_t i = 0; i < un; ++i) col->int64Vals[i] = candidateScoresPntrs.at(static_cast<int>(i))->ionMobilityIndex;
            });
            addCol(ION_MOBILITY_INDEX_START, ParquetTypedColumn::Kind::Int64, [&candidateScoresPntrs, un](ParquetTypedColumn *col) {
                col->int64Vals.resize(un);
                for (std::size_t i = 0; i < un; ++i) col->int64Vals[i] = candidateScoresPntrs.at(static_cast<int>(i))->ionMobilityIndexStart;
            });
            addCol(ION_MOBILITY_INDEX_END, ParquetTypedColumn::Kind::Int64, [&candidateScoresPntrs, un](ParquetTypedColumn *col) {
                col->int64Vals.resize(un);
                for (std::size_t i = 0; i < un; ++i) col->int64Vals[i] = candidateScoresPntrs.at(static_cast<int>(i))->ionMobilityIndexEnd;
            });
        }

        // Populate all columns in parallel across all threads
        QVector<QFuture<void>> colFutures;
        colFutures.reserve(static_cast<int>(columns.size()));
        for (std::size_t idx = 0; idx < columns.size(); ++idx) {
            ParquetTypedColumn *colPtr = &columns[idx];
            colFutures.push_back(QtConcurrent::run([colPtr, &builders, idx]() { builders[idx](colPtr); }));
        }
        for (auto &f : colFutures) f.waitForFinished();

        std::vector<std::array<float, 12>>().swap(mzSearchedRows);
        e = ParquetReader::writeTypedColumns(&columns, resultsFilePath); ree;

        ERR_RETURN
    }

    bool isCandidateScoresWritable(const CandidateScores *candidateScores) {
        if (candidateScores == nullptr || candidateScores->targetDecoyCandidatePair == nullptr) {
            return false;
        }

        constexpr int requiredOutputIonCount = 12;
        return candidateScores->integrations.size() >= requiredOutputIonCount;
    }

    int removeNonWritableCandidateScores(QVector<CandidateScores*> *candidateScoresPntrs) {
        if (candidateScoresPntrs == nullptr || candidateScoresPntrs->isEmpty()) {
            return 0;
        }

        const int originalSize = candidateScoresPntrs->size();
        const auto terminator = std::remove_if(
            candidateScoresPntrs->begin(),
            candidateScoresPntrs->end(),
            [](const CandidateScores *candidateScores) {
                return !isCandidateScoresWritable(candidateScores);
            }
            );
        candidateScoresPntrs->erase(terminator, candidateScoresPntrs->end());
        return originalSize - candidateScoresPntrs->size();
    }

    QString cleanTsvField(QString value) {
        value.replace('\t', ' ');
        value.replace('\n', ' ');
        value.replace('\r', ' ');
        return value;
    }

    Err writeCandidateScoresDebug(
        const QVector<CandidateScores*> &candidateScoresPntrs,
        const QString &suffix,
        const QString &outputFolderPath,
        const QString &msDataFilePath
        ) {

        ERR_INIT

        if (candidateScoresPntrs.isEmpty() || msDataFilePath.isEmpty()) {
            ERR_RETURN
        }

        const auto featureValue = [](const CandidateScores *cs, Features feature) {
            return cs->featuresArray.isEmpty() ? 0.0f : cs->featuresArray[feature];
        };

        QString resultsFilePath = msDataFilePath
                                  + S_GLOBAL_SETTINGS.DOT_RADIANT_DIA_FILE_EXTENSION
                                  + suffix;

        if (!outputFolderPath.isEmpty()) {
            const QFileInfo fileInfo(resultsFilePath);
            resultsFilePath = outputFolderPath + fileInfo.fileName();
        }

        QFile file(resultsFilePath);
        if (!file.open(QIODevice::WriteOnly | QIODevice::Text)) {
            rrr(eFileError);
        }

        QTextStream out(&file);
        out << "PairPointer\tPairKey\tCandidateRowIsDecoy\tLibraryEntryIsDecoy\t"
            << "PeptideStringWithMods\tCharge\tTargetKey\tIsDecoy\tClassifierScore\tDiscriminantScore\tQValue\t"
            << "ClassifierFold\t"
            << "CosineSimSum100\tCosineSimSum45\tCosineSimSpectrumOverTimeCubed\tCosineSim100MS1\t"
            << "IonMobilityLibrary\tIonMobilityFound\tIonMobilityIndex\tIonMobilityIndexStart\tIonMobilityIndexEnd\t"
            << "IonMobilityDeltaAbs\tMs2IonMobilityWeightedDeltaAbs\tMs2IonMobilityApexDeltaAbsMean\t"
            << "Ms2IonMobilityMatchedIonFraction\tMs2IonMobilityRtApexAgreementFraction\tScanTime\tScanTimeDeltaAbs\t"
            << "TotalIntensityLog\tProteinGroup";
        for (int i = 1; i <= 12; ++i) {
            out << "\tMzSearched" << i;
        }
        out << '\n';

        int writtenCount = 0;
        for (const CandidateScores *cs : candidateScoresPntrs) {
            if (cs == nullptr
                || cs->targetDecoyCandidatePair == nullptr) {
                continue;
            }

            const QString pairPointer = QString::number(
                reinterpret_cast<quintptr>(cs->targetDecoyCandidatePair),
                16
                );
            const QString pairKey = cs->targetDecoyCandidatePair->peptideStringWithMods()
                                    + QStringLiteral("|z")
                                    + QString::number(cs->targetDecoyCandidatePair->charge())
                                    + QStringLiteral("|")
                                    + cs->targetKey
                                    + QStringLiteral("|")
                                    + pairPointer;

            out << pairPointer << '\t'
                << cleanTsvField(pairKey) << '\t'
                << cs->isDecoy << '\t'
                << cs->targetDecoyCandidatePair->isDecoy() << '\t'
                << cleanTsvField(cs->targetDecoyCandidatePair->peptideStringWithMods()) << '\t'
                << cs->targetDecoyCandidatePair->charge() << '\t'
                << cleanTsvField(cs->targetKey) << '\t'
                << (cs->isDecoy || cs->targetDecoyCandidatePair->isDecoy()) << '\t'
                << cs->classifierScore << '\t'
                << cs->discriminantScore << '\t'
                << cs->qValue << '\t'
                << cs->classifierFold << '\t'
                << featureValue(cs, CosineSimSum100) << '\t'
                << featureValue(cs, CosineSimSum45) << '\t'
                << featureValue(cs, CosineSimSpectrumOverTimeCubed) << '\t'
                << featureValue(cs, CosineSim100MS1) << '\t'
                << cs->targetDecoyCandidatePair->iIM() << '\t'
                << cs->imDriftTime << '\t'
                << cs->ionMobilityIndex << '\t'
                << cs->ionMobilityIndexStart << '\t'
                << cs->ionMobilityIndexEnd << '\t'
                << featureValue(cs, IonMobilityDeltaAbs) << '\t'
                << featureValue(cs, Ms2IonMobilityWeightedDeltaAbs) << '\t'
                << featureValue(cs, Ms2IonMobilityApexDeltaAbsMean) << '\t'
                << featureValue(cs, Ms2IonMobilityMatchedIonFraction) << '\t'
                << featureValue(cs, Ms2IonMobilityRtApexAgreementFraction) << '\t'
                << cs->scanTime << '\t'
                << featureValue(cs, ScanTimeDeltaAbs) << '\t'
                << featureValue(cs, TotalIntensityLog) << '\t'
                << cleanTsvField(cs->proteinGroup);
            const QVector<MS2Ion> &ms2Ions = cs->isDecoy
                ? cs->targetDecoyCandidatePair->ms2IonsDecoy()
                : cs->targetDecoyCandidatePair->ms2IonsTarget();
            for (int i = 0; i < 12; ++i) {
                out << '\t' << (i < ms2Ions.size() ? ms2Ions.at(i).mz : -1.0);
            }
            out << '\n';
            ++writtenCount;
        }

        file.close();

        qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed())
                 << "Wrote candidate debug table"
                 << resultsFilePath
                 << writtenCount
                 << "rows from"
                 << candidateScoresPntrs.size()
                 << "target/decoy rows";

        ERR_RETURN
    }

    bool isIonMobilityOnlyFeature(const Features feature) {
        switch (feature) {
        case Ms1IntensityFoundApex100IM:
        case IonMobilityDelta:
        case IonMobilityDeltaAbs:
        case IonMobilityPdAbs:
        case Ms2IonMobilityWeightedDelta:
        case Ms2IonMobilityWeightedDeltaAbs:
        case Ms2IonMobilityApexDeltaAbsMean:
        case Ms2IonMobilityMatchedIonFraction:
        case Ms2IonMobilityMatchedIonFractionWeighted:
        case Ms2IonMobilityMatchedTop3IonFraction:
        case Ms2IonMobilityRtApexAgreementFraction:
            return true;
        default:
            return false;
        }
    }

    void removeIonMobilityOnlyFeatures(QVector<Features> *features) {
        const auto terminator = std::remove_if(
            features->begin(),
            features->end(),
            isIonMobilityOnlyFeature
            );
        features->erase(terminator, features->end());
    }

    void appendFeatureIfMissing(QVector<Features> *features, const Features feature) {
        if (!features->contains(feature)) {
            features->push_back(feature);
        }
    }

    void configureWorkflowFeaturesForReader(
        bool hasIonMobility,
        QVector<Features> *calibratomaticFeatures,
        QVector<Features> *ppmOptimizationFeatures,
        QVector<Features> *neuralNetFeatures
        ) {

        *calibratomaticFeatures = DiscriminantScoretron::featuresCalibration();
        *ppmOptimizationFeatures = DiscriminantScoretron::featuresOptimization();
        *neuralNetFeatures = DiscriminantScoretron::featuresNeuralNetwork();

        if (!hasIonMobility) {
            removeIonMobilityOnlyFeatures(calibratomaticFeatures);
            removeIonMobilityOnlyFeatures(ppmOptimizationFeatures);
            removeIonMobilityOnlyFeatures(neuralNetFeatures);
            return;
        }

        removeIonMobilityOnlyFeatures(calibratomaticFeatures);
        removeIonMobilityOnlyFeatures(ppmOptimizationFeatures);
        removeIonMobilityOnlyFeatures(neuralNetFeatures);

        appendFeatureIfMissing(calibratomaticFeatures, Ms1IntensityFoundApex100IM);
        appendFeatureIfMissing(calibratomaticFeatures, IonMobilityDeltaAbs);
        appendFeatureIfMissing(calibratomaticFeatures, IonMobilityPdAbs);
        appendFeatureIfMissing(calibratomaticFeatures, Ms2IonMobilityWeightedDeltaAbs);
        appendFeatureIfMissing(calibratomaticFeatures, Ms2IonMobilityApexDeltaAbsMean);
        appendFeatureIfMissing(calibratomaticFeatures, Ms2IonMobilityMatchedIonFraction);
        appendFeatureIfMissing(calibratomaticFeatures, Ms2IonMobilityRtApexAgreementFraction);

        appendFeatureIfMissing(ppmOptimizationFeatures, Ms1IntensityFoundApex100IM);
        appendFeatureIfMissing(ppmOptimizationFeatures, IonMobilityDeltaAbs);
        appendFeatureIfMissing(ppmOptimizationFeatures, IonMobilityPdAbs);
        appendFeatureIfMissing(ppmOptimizationFeatures, Ms2IonMobilityWeightedDeltaAbs);
        appendFeatureIfMissing(ppmOptimizationFeatures, Ms2IonMobilityApexDeltaAbsMean);
        appendFeatureIfMissing(ppmOptimizationFeatures, Ms2IonMobilityMatchedIonFraction);
        appendFeatureIfMissing(ppmOptimizationFeatures, Ms2IonMobilityRtApexAgreementFraction);

        appendFeatureIfMissing(neuralNetFeatures, Ms1IntensityFoundApex100IM);
        appendFeatureIfMissing(neuralNetFeatures, IonMobilityDelta);
        appendFeatureIfMissing(neuralNetFeatures, IonMobilityDeltaAbs);
        appendFeatureIfMissing(neuralNetFeatures, IonMobilityPdAbs);
        appendFeatureIfMissing(neuralNetFeatures, Ms2IonMobilityWeightedDelta);
        appendFeatureIfMissing(neuralNetFeatures, Ms2IonMobilityWeightedDeltaAbs);
        appendFeatureIfMissing(neuralNetFeatures, Ms2IonMobilityApexDeltaAbsMean);
        appendFeatureIfMissing(neuralNetFeatures, Ms2IonMobilityMatchedIonFraction);
        appendFeatureIfMissing(neuralNetFeatures, Ms2IonMobilityMatchedIonFractionWeighted);
        appendFeatureIfMissing(neuralNetFeatures, Ms2IonMobilityMatchedTop3IonFraction);
        appendFeatureIfMissing(neuralNetFeatures, Ms2IonMobilityRtApexAgreementFraction);
    }

}//namespace
Err PythiaDIAFFWorkflow::processFile(const QString &msDataFilePath) {

    ERR_INIT

    e = ErrorUtils::fileExists(msDataFilePath); ree;
    MsReaderPointerAcc msReaderPointerAcc;

    msReaderPointerAcc.setUseLazyLoading(m_pythiaParameters.useLazyLoading);
    msReaderPointerAcc.setImHandlingMode(m_pythiaParameters.imHandlingMode);
    msReaderPointerAcc.setThreadCount(m_pythiaParameters.threadCount);

    const bool hasAnalysisScanTimeRange
        = m_pythiaParameters.analysisScanTimeMin >= 0.0
          && m_pythiaParameters.analysisScanTimeMax > m_pythiaParameters.analysisScanTimeMin;
    e = msReaderPointerAcc.openFile(msDataFilePath); ree;

    const QString msFilePathForOutput = msReaderPointerAcc.ptr->filePath();
    const bool includeIonMobilityForOutput = msReaderPointerAcc.ptr->hasIonMobility();

    if (hasAnalysisScanTimeRange) {
        e = msReaderPointerAcc.ptr->restrictScanTimeRange(
            static_cast<ScanTime>(m_pythiaParameters.analysisScanTimeMin),
            static_cast<ScanTime>(m_pythiaParameters.analysisScanTimeMax)
            ); ree;
    }
    msReaderPointerAcc.ptr->printSize();

    configureWorkflowFeaturesForReader(
        msReaderPointerAcc.ptr->hasIonMobility(),
        &m_calibratomaticFeatures,
        &m_ppmOptimizationFeatures,
        &m_neuralNetFeatures
        );

    const bool alignMs1ScanTimes = m_pythiaParameters.alignMs1ScanTimes;
    QScopedValueRollback<bool> restoreMs1Alignment(m_pythiaParameters.alignMs1ScanTimes, false);

    e = m_targetDecoyCandidatePairScoretron.init(
            m_pythiaParameters,
            &msReaderPointerAcc
            ); ree;

    {

        MsCalibratomaticSettertron msCalibratomaticSettertron;
        e = msCalibratomaticSettertron.init(
            m_calibratomaticFeatures,
            &m_pythiaParameters,
            &msReaderPointerAcc,
            &m_targetDecoyCandidatePairManager,
            &m_targetDecoyCandidatePairScoretron,
            false
            ); ree;
        e = msCalibratomaticSettertron.buildCalibration(&m_msCalibratomatic);

        if (e != eNoError) {

            qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed()) << "Retrying calibration w/ exclusion";

            MsCalibratomaticSettertron msCalibratomaticSettertronBackup;
            e = msCalibratomaticSettertronBackup.init(
                m_calibratomaticFeatures,
                &m_pythiaParameters,
                &msReaderPointerAcc,
                &m_targetDecoyCandidatePairManager,
                &m_targetDecoyCandidatePairScoretron,
                true
                ); ree;
            e = msCalibratomaticSettertronBackup.buildCalibration(&m_msCalibratomatic);
            if (e != eNoError) {
                qWarning() << "Could not find enough significant PSMs for calibration";
                eee_absorb;
            }
        }
    }

    if (m_pythiaParameters.ms2ExtractionWidthPPMOverride > 0.0) {
        m_pythiaParameters.ms2ExtractionWidthPPM = m_pythiaParameters.ms2ExtractionWidthPPMOverride;
        m_pythiaParameters.ms1ExtractionWidthPPM = m_pythiaParameters.ms1ExtractionWidthPPMOverride;

        if (m_pythiaParameters.ms1ExtractionWidthPPMOverride < 0.0) {
            m_pythiaParameters.ms1ExtractionWidthPPM = m_pythiaParameters.ms2ExtractionWidthPPM;
        }
        e = m_targetDecoyCandidatePairScoretron.setPythiaParameters(m_pythiaParameters); ree;

        qDebug()
        << qPrintable(S_GLOBAL_TIMER.elapsed())
        << "Ms2 Accuracy overridden to" << m_pythiaParameters.ms2ExtractionWidthPPM;
        qDebug()
        << qPrintable(S_GLOBAL_TIMER.elapsed())
        << "Ms1 Accuracy overridden to" << m_pythiaParameters.ms1ExtractionWidthPPM;
    }
    else {
        OptimizeMassAccuracyPPMSettertron msOptimizeMassAccuracyPPMSettertron;
        e = msOptimizeMassAccuracyPPMSettertron.initExec(
            m_ppmOptimizationFeatures,
            &msReaderPointerAcc,
            &m_msCalibratomatic,
            &m_pythiaParameters,
            &m_targetDecoyCandidatePairScoretron,
            &m_targetDecoyPairPntrs
            ); ree;
    }

    m_pythiaParameters.alignMs1ScanTimes
        = alignMs1ScanTimes && !msReaderPointerAcc.ptr->hasIonMobility();
    e = m_targetDecoyCandidatePairScoretron.setPythiaParameters(m_pythiaParameters); ree;

    int targetCountBelowFDRThreshold;
    e = mainAnalysis(
        &msReaderPointerAcc,
        &targetCountBelowFDRThreshold
     ); ree;

    m_targetDecoyCandidatePairScoretron.releaseScoringData();
    msReaderPointerAcc.ptr->closeFile();
#ifdef __GLIBC__
    malloc_trim(0);
#endif

    QVector<CandidateScores*> candidateScoresTargetsAndDecoys;
    e = PythiaDIAFFWorkflowSharedMethods::buildCandidateScoresPtrs(
        m_candidateScorePairs,
        &candidateScoresTargetsAndDecoys
        ); ree;

    e = applyFragmentCompetition(&candidateScoresTargetsAndDecoys); ree;

    e = populateAltIdTargetKeys(&candidateScoresTargetsAndDecoys); ree;

// #define WRITE_DISC_RESULTS
#ifdef WRITE_DISC_RESULTS
    const QString resultsFilePath = "disc_score_results_" + QString::number(m_pythiaParameters.threadCount) +".prq";
    QVector<CandidateScoresReaderRow> candidateScoreReaderRows;
    std::transform(
            candidateScoresTargetsAndDecoys.begin(),
            candidateScoresTargetsAndDecoys.end(),
            std::back_inserter(candidateScoreReaderRows),
            [](const CandidateScores *cs){return CandidateScoresReaderRow::buildCandidateScoresReaderRow(cs);}
            );
    e = ParquetReader::write(candidateScoreReaderRows, resultsFilePath); ree;
#endif

    QVector<CandidateScores*> candidateScoreClassifierPntrs;
    bool usedDiscriminantFallback = false;
    e = applyNeuralNetClassifier(
            candidateScoresTargetsAndDecoys,
            msFilePathForOutput,
            S_GLOBAL_SETTINGS.NUMBER_OF_THE_BEAST,
            &candidateScoreClassifierPntrs,
            &usedDiscriminantFallback
            ); ree;

    const int removedNonWritableCandidateScores = removeNonWritableCandidateScores(&candidateScoreClassifierPntrs);
    if (removedNonWritableCandidateScores > 0) {
        qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed())
                 << "Removed non-writable candidate score rows"
                 << removedNonWritableCandidateScores;
    }

    if (candidateScoreClassifierPntrs.isEmpty()) {
        qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed())
                 << "No writable candidate score rows after neural-net filtering; skipping result write";
        ERR_RETURN
    }

    const bool postNeuralNetCompetition =
        m_pythiaParameters.postNeuralNetSharedFragments > 0;
    bool deduplicatedCandidates = false;
    if (postNeuralNetCompetition) {
        const int before = candidateScoreClassifierPntrs.size();
        e = PostNeuralNetCompetition::apply(
            m_pythiaParameters.postNeuralNetSharedFragments,
            &candidateScoreClassifierPntrs); ree;
        qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed())
                 << "Fragment competition after neural net"
                 << "minimum_shared_fragments"
                 << m_pythiaParameters.postNeuralNetSharedFragments
                 << "candidate_rows" << before << "->"
                 << candidateScoreClassifierPntrs.size()
                 << "confidence" << "tied +1 precursor q-values";
        if (candidateScoreClassifierPntrs.isEmpty()) {
            qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed())
                     << "No candidates after post-neural-net competition; skipping result write";
            ERR_RETURN
        }
    } else {
        const int beforeDedup = candidateScoreClassifierPntrs.size();
        deduplicateOverlappingWindowCandidates(
            &candidateScoreClassifierPntrs,
            !usedDiscriminantFallback);
        deduplicatedCandidates = (beforeDedup != candidateScoreClassifierPntrs.size());
        if (deduplicatedCandidates) {
            qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed())
                     << "Precursor deduplication (postNN=0) candidate_rows"
                     << beforeDedup << "->" << candidateScoreClassifierPntrs.size();
        }
    }

    int targetCountBelowFDRThresholdOnePercent;
    e = FDRCLassifierNeuralNet::countScoreCandidatesByFDR(
        candidateScoreClassifierPntrs,
        m_pythiaParameters.percentFDR / 100.0,
        &targetCountBelowFDRThresholdOnePercent
        ); ree;

    qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed())
             << "Pre Neural Net PSMs Count" << targetCountBelowFDRThreshold
             << "| Post Neural Net Count PSMs" << targetCountBelowFDRThresholdOnePercent;

    const auto candidateFeatureValue = [](const CandidateScores *cs, Features feature) {
        return cs->featuresArray.isEmpty() ? 0.0f : cs->featuresArray[feature];
    };
    const bool candidateScoresSortedHiLo = postNeuralNetCompetition
        ? std::is_sorted(
            candidateScoreClassifierPntrs.begin(),
            candidateScoreClassifierPntrs.end(),
            [](const CandidateScores *left, const CandidateScores *right) {
                return left->classifierScore < right->classifierScore;
            })
        : usedDiscriminantFallback
        ? std::is_sorted(
            candidateScoreClassifierPntrs.begin(),
            candidateScoreClassifierPntrs.end(),
            [&candidateFeatureValue](const CandidateScores *l, const CandidateScores *r) {
                if (MathUtils::tSame(l->discriminantScore, r->discriminantScore, S_GLOBAL_SETTINGS.ROUNDING_PRECISION_DECIMAL)) {
                    if (MathUtils::tSame(candidateFeatureValue(l, CosineSimSum100), candidateFeatureValue(r, CosineSimSum100), S_GLOBAL_SETTINGS.ROUNDING_PRECISION_DECIMAL)) {
                        if (MathUtils::tSame(candidateFeatureValue(l, CosineSimSpectrumOverTime), candidateFeatureValue(r, CosineSimSpectrumOverTime), S_GLOBAL_SETTINGS.ROUNDING_PRECISION_DECIMAL)) {
                            return l->isDecoy > r->isDecoy;
                        }
                        return candidateFeatureValue(l, CosineSimSpectrumOverTime) > candidateFeatureValue(r, CosineSimSpectrumOverTime);
                    }
                    return candidateFeatureValue(l, CosineSimSum100) > candidateFeatureValue(r, CosineSimSum100);
                }
                return l->discriminantScore > r->discriminantScore;
            })
        : deduplicatedCandidates
        ? std::is_sorted(
            candidateScoreClassifierPntrs.begin(),
            candidateScoreClassifierPntrs.end(),
            &PythiaDIAFFWorkflow::classifierScoreBucketLess)
        : std::is_sorted(
            candidateScoreClassifierPntrs.begin(),
            candidateScoreClassifierPntrs.end(),
            [](const CandidateScores *left, const CandidateScores *right) {
                if (MathUtils::tSame(
                        left->classifierScore,
                        right->classifierScore,
                        S_GLOBAL_SETTINGS.ROUNDING_PRECISION_DECIMAL)) {
                    return left->discriminantScore > right->discriminantScore;
                }
                return left->classifierScore < right->classifierScore;
            });
    e = ErrorUtils::isTrue(candidateScoresSortedHiLo); ree;

    if (m_pythiaParameters.reannotate) {
        e = updateProteinGroupAnnotation(
                m_fastaUri,
                targetCountBelowFDRThresholdOnePercent,
                &candidateScoreClassifierPntrs
                ); ree;
    }

    e = IdLevelQValueAnnotator::annotate(
        &candidateScoreClassifierPntrs,
        !usedDiscriminantFallback,
        0.0
        ); ree;

    if (postNeuralNetCompetition) {
        for (CandidateScores *candidate : candidateScoreClassifierPntrs) {
            candidate->precursorQValue = candidate->qValue;
            candidate->isBestPrecursorCandidate = 1;
        }
    }

    filterDecoysOrNot(&candidateScoreClassifierPntrs);

    if (m_pythiaParameters.writeRadiantDIA) {
        e = writePythiaDIA(
            candidateScoreClassifierPntrs,
            m_pythiaParameters.shortReport,
            m_outputFolderPath,
            msFilePathForOutput,
            includeIonMobilityForOutput
            ); ree;
    }

    ERR_RETURN
}

Err PythiaDIAFFWorkflow::setCalibratomaticFeatures(const QVector<Features> &features) {
    ERR_INIT
    e = ErrorUtils::isNotEmpty(features); ree;
    m_calibratomaticFeatures = features;
    ERR_RETURN
}

Err PythiaDIAFFWorkflow::setPPMOptimizationFeatures(const QVector<Features> &features) {
    ERR_INIT
    e = ErrorUtils::isNotEmpty(features); ree;
    m_ppmOptimizationFeatures = features;
    ERR_RETURN
}

Err PythiaDIAFFWorkflow::setNeuralNetFeatures(const QVector<Features> &features) {
    ERR_INIT
    e = ErrorUtils::isNotEmpty(features); ree;
    m_neuralNetFeatures = features;
    ERR_RETURN
}

ResultsSummary PythiaDIAFFWorkflow::resultsSummary() const {
    return m_resultsSummary;
}

Err PythiaDIAFFWorkflow::mainAnalysis(
        const MsReaderPointerAcc *msReaderPointerAcc,
        int *targetCountBelowFDRThresholdOnePercent
        ) {

    ERR_INIT

    e = ErrorUtils::isTrue(m_targetDecoyCandidatePairScoretron.isInit()); ree;

	    m_candidateScorePairs.clear();

    constexpr int topNMs2IonsMainAnalysis = 12;
    constexpr bool useTopNIntegrationsParameter = false;

    qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed())
            << "Using top:"
            << topNMs2IonsMainAnalysis
            << "fragments for main analysis";

    QElapsedTimer et;
    et.start();

    const QVector<MsScanInfo> uniqueMsScanInfos = msReaderPointerAcc->ptr->getUniqueTandemMsScanInfos();

    qDebug()
    << qPrintable(S_GLOBAL_TIMER.elapsed())
    << "TargetKeys size:" << uniqueMsScanInfos.size();

    constexpr int splitter = 2;
    const int threadCount = uniqueMsScanInfos.size() < m_pythiaParameters.threadCount
                          ? std::min(uniqueMsScanInfos.size() * splitter, m_pythiaParameters.threadCount)
                          : m_pythiaParameters.threadCount;

    m_weights = DiscriminantScoretron::defaultWeights(m_ppmOptimizationFeatures);

    const float minPeakCount
        = static_cast<float>(m_pythiaParameters.mainMinSimultaneousFragments) - 0.1f;
    m_candidateScorePairs.clear();
    e = m_targetDecoyCandidatePairScoretron.scoreTargetDecoyPairs(
            m_ppmOptimizationFeatures,
            topNMs2IonsMainAnalysis,
            m_msCalibratomatic,
            minPeakCount,
            threadCount,
            useTopNIntegrationsParameter,
            uniqueMsScanInfos,
            m_weights,
            &m_targetDecoyPairPntrs,
            &m_candidateScorePairs,
            true
            ); ree

    qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed()) << "Targets scored" << et.restart() << "mSec";

    QVector<CandidateScores*> candidateScoresVecBatchPntrs;
    QMap<int, int> fdrVsCounts;
    QVector<float> weights;
    e = PythiaDIAFFWorkflowSharedMethods::processBatch(
        m_ppmOptimizationFeatures,
        m_candidateScorePairs,
        m_pythiaParameters,
        &candidateScoresVecBatchPntrs,
        &fdrVsCounts,
        &weights,
        false
        ); ree;

    QString fdrString;
    e = FDRCLassifierNeuralNet::outPutFDRCounts(fdrVsCounts, &fdrString); ree;

    qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed()) << "Targets resulted" << et.restart() << "mSec";
    qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed()) << qPrintable(fdrString);

    constexpr double fdrThresholdOnePercent = 0.01;
    e = FDRCLassifierNeuralNet::countScoreCandidatesByFDR(
            candidateScoresVecBatchPntrs,
            fdrThresholdOnePercent,
            targetCountBelowFDRThresholdOnePercent
    ); ree;

    PythiaDIAFFWorkflowSharedMethods::sortCandidatePointersDiscScoreDesc(&candidateScoresVecBatchPntrs);

    ERR_RETURN
}

namespace {
    bool is_nn_decoy(const CandidateScores *candidate_scores) {
        return candidate_scores->isDecoy || candidate_scores->targetDecoyCandidatePair->isDecoy();
    }

    bool is_nn_decoy(const KarnnNNTarget &kt) {
        return is_nn_decoy(kt.candidateScores);
    }

    float get_nn_decoy_label(const KarnnNNTarget &kt) {
        // Note: for decoy-origin candidates, label both elements of the pair as decoys
        return is_nn_decoy(kt) ? 1.0f : 0.0f;
    }

    Err minMaxScaleScores(
            QVector<KarnnNNTarget> *karnnNNTargets
            ) {

        ERR_INIT

        e = ErrorUtils::isNotEmpty(*karnnNNTargets); ree;

        const int nRows = karnnNNTargets->size();
        const int nCols = karnnNNTargets->first().scoreVecNormalized.size();
        if (nCols <= 0) {
            ERR_RETURN
        }

        if (nRows < 4096) {
            QVector<QVector<float>> vecs;
            vecs.reserve(nRows);
            for (const KarnnNNTarget &kt : *karnnNNTargets) {
                vecs.push_back(kt.scoreVecNormalized);
            }
            Eigen::MatrixX<float> mat = EigenUtils::convertQVectorsToEigenMatrix(vecs);
            EigenUtils::minMaxScaleMatrix(&mat);
            const QVector<QVector<float>> vecsNorm = EigenUtils::convertEigenMatrixToQVectors(mat);
            e = ErrorUtils::isEqual(vecsNorm.size(), nRows); ree;
            for (int i = 0; i < nRows; ++i) {
                (*karnnNNTargets)[i].scoreVecNormalized = vecsNorm.at(i);
            }
            ERR_RETURN
        }

        const int chunks = qBound(1, ParallelUtils::globalThreadPoolThreadCount(), nRows);
        const int chunkSize = (nRows + chunks - 1) / chunks;
        std::vector<std::vector<float>> chunkMins(
            static_cast<size_t>(chunks),
            std::vector<float>(static_cast<size_t>(nCols), std::numeric_limits<float>::infinity()));
        std::vector<std::vector<float>> chunkMaxs(
            static_cast<size_t>(chunks),
            std::vector<float>(static_cast<size_t>(nCols), -std::numeric_limits<float>::infinity()));
        std::vector<uint8_t> chunkHasNaN(static_cast<size_t>(chunks), 0);

        {
            QVector<QFuture<void>> futures;
            futures.reserve(chunks);
            for (int c = 0; c < chunks; ++c) {
                const int start = c * chunkSize;
                const int end = std::min(nRows, start + chunkSize);
                if (start >= end) break;
                futures.push_back(QtConcurrent::run([karnnNNTargets, &chunkMins, &chunkMaxs, &chunkHasNaN, nCols, c, start, end]() {
                    float *chunkMin = chunkMins[static_cast<size_t>(c)].data();
                    float *chunkMax = chunkMaxs[static_cast<size_t>(c)].data();
                    for (int row = start; row < end; ++row) {
                        const float *values = karnnNNTargets->at(row).scoreVecNormalized.constData();
                        for (int col = 0; col < nCols; ++col) {
                            const float value = values[col];
                            if (std::isnan(value)) {
                                chunkHasNaN[static_cast<size_t>(c)] = 1;
                                continue;
                            }
                            if (value < chunkMin[col]) chunkMin[col] = value;
                            if (value > chunkMax[col]) chunkMax[col] = value;
                        }
                    }
                }));
            }
            for (auto &future : futures) future.waitForFinished();
        }

        const bool hasNaN = std::any_of(chunkHasNaN.begin(), chunkHasNaN.end(), [](uint8_t value) { return value != 0; });
        if (hasNaN) {
            QVector<QVector<float>> vecs;
            vecs.reserve(nRows);
            for (const KarnnNNTarget &kt : *karnnNNTargets) {
                vecs.push_back(kt.scoreVecNormalized);
            }
            Eigen::MatrixX<float> mat = EigenUtils::convertQVectorsToEigenMatrix(vecs);
            EigenUtils::minMaxScaleMatrix(&mat);
            const QVector<QVector<float>> vecsNorm = EigenUtils::convertEigenMatrixToQVectors(mat);
            e = ErrorUtils::isEqual(vecsNorm.size(), nRows); ree;
            for (int i = 0; i < nRows; ++i) {
                (*karnnNNTargets)[i].scoreVecNormalized = vecsNorm.at(i);
            }
            ERR_RETURN
        }

        std::vector<float> minValues(static_cast<size_t>(nCols), std::numeric_limits<float>::infinity());
        std::vector<float> minMaxDiffs(static_cast<size_t>(nCols), 1.0f);
        for (int col = 0; col < nCols; ++col) {
            float minValue = std::numeric_limits<float>::infinity();
            float maxValue = -std::numeric_limits<float>::infinity();
            for (int c = 0; c < chunks; ++c) {
                minValue = std::min(minValue, chunkMins[static_cast<size_t>(c)][static_cast<size_t>(col)]);
                maxValue = std::max(maxValue, chunkMaxs[static_cast<size_t>(c)][static_cast<size_t>(col)]);
            }
            minValues[static_cast<size_t>(col)] = minValue;
            minMaxDiffs[static_cast<size_t>(col)] = std::max(maxValue - minValue, std::numeric_limits<float>::min());
        }

        {
            QVector<QFuture<void>> futures;
            futures.reserve(chunks);
            for (int c = 0; c < chunks; ++c) {
                const int start = c * chunkSize;
                const int end = std::min(nRows, start + chunkSize);
                if (start >= end) break;
                futures.push_back(QtConcurrent::run([karnnNNTargets, &minValues, &minMaxDiffs, nCols, start, end]() {
                    const float *minValue = minValues.data();
                    const float *minMaxDiff = minMaxDiffs.data();
                    for (int row = start; row < end; ++row) {
                        float *values = (*karnnNNTargets)[row].scoreVecNormalized.data();
                        for (int col = 0; col < nCols; ++col) {
                            const float scaledValue = (values[col] - minValue[col]) / minMaxDiff[col];
                            values[col] = std::isnan(scaledValue) ? 0.0f : scaledValue;
                        }
                    }
                }));
            }
            for (auto &future : futures) future.waitForFinished();
        }

        ERR_RETURN
    }

    Err buildNeuralNetFamilyTranches(
            const QVector<KarnnNNTarget> &karnnNNTargets,
            int foldCount,
            QVector<QVector<KarnnNNTarget>> *tranches
            ) {

        ERR_INIT

        if (tranches == nullptr || karnnNNTargets.isEmpty() || foldCount < 2
            || foldCount > karnnNNTargets.size()) {
            rrr(eValueError);
        }

        const int n = karnnNNTargets.size();
        QVector<QString> familyNames(n);
        for (const KarnnNNTarget &target : karnnNNTargets) {
            if (target.candidateScores == nullptr
                || target.candidateScores->targetDecoyCandidatePair == nullptr) {
                rrr(eValueError);
            }
        }

        if (n < 4096) {
            for (int row = 0; row < n; ++row) {
                familyNames[row] = NeuralNetFamilyFolds::canonicalFamily(
                    karnnNNTargets.at(row).candidateScores->targetDecoyCandidatePair->peptideStringWithMods());
            }
        } else {
            const int chunks = std::min(n, ParallelUtils::globalThreadPoolThreadCount());
            const int chunkSize = (n + chunks - 1) / chunks;
            QVector<QFuture<void>> futures;
            futures.reserve(chunks);
            for (int c = 0; c < chunks; ++c) {
                const int start = c * chunkSize;
                const int end = std::min(n, start + chunkSize);
                if (start >= end) break;
                futures.push_back(QtConcurrent::run([&karnnNNTargets, &familyNames, start, end]() {
                    for (int row = start; row < end; ++row) {
                        familyNames[row] = NeuralNetFamilyFolds::canonicalFamily(
                            karnnNNTargets.at(row).candidateScores->targetDecoyCandidatePair->peptideStringWithMods());
                    }
                }));
            }
            for (auto &future : futures) future.waitForFinished();
        }

        QVector<int> rowFolds;
        if (!NeuralNetFamilyFolds::buildFoldAssignments(familyNames, foldCount, &rowFolds)) {
            rrr(eValueError);
        }

        tranches->clear();
        tranches->resize(foldCount);
        for (int row = 0; row < karnnNNTargets.size(); ++row) {
            (*tranches)[rowFolds.at(row)].push_back(karnnNNTargets.at(row));
        }

        ERR_RETURN
    }

    Err buildKarnnNNTargetsNormalized(
        const QVector<Features> &neuralNetFeatures,
        const QVector<CandidateScores*> &candidateScoresTargetsAndDecoysFDRFiltered,
        QVector<KarnnNNTarget> *karnnNNTargetsNorm
    ){

        ERR_INIT

        e = ErrorUtils::isNotEmpty(candidateScoresTargetsAndDecoysFDRFiltered); ree;

        const int n = candidateScoresTargetsAndDecoysFDRFiltered.size();
        QVector<KarnnNNTarget> karnnNNTargets(n);
        const auto buildTarget = [&candidateScoresTargetsAndDecoysFDRFiltered, &neuralNetFeatures, &karnnNNTargets](int i) {
            CandidateScores *cs = candidateScoresTargetsAndDecoysFDRFiltered.at(i);
            KarnnNNTarget &karnnNnTarget = karnnNNTargets[i];
            karnnNnTarget.candidateScores = cs;

// #define WRITE_KARNNN_NORM_TO_FILE
#ifdef WRITE_KARNNN_NORM_TO_FILE
            karnnNnTarget.scoreVecNormalized = = CandidateScores::selectFeaturesArrayFeatures(
                    cs->featuresArray,
                    DiscriminantScoretron::featuresNeuralNetwork()
                    );
#else
        karnnNnTarget.scoreVecNormalized = CandidateScores::selectFeaturesArrayFeatures(
            cs->featuresArray,
            neuralNetFeatures
            );
#endif

            NeuralNetFeatureTransforms::logIntensityFeatures(
                neuralNetFeatures,
                &karnnNnTarget.scoreVecNormalized
                );
        };

        if (n < 4096) {
            for (int i = 0; i < n; ++i) {
                buildTarget(i);
            }
        } else {
            const int chunks = std::min(n, ParallelUtils::globalThreadPoolThreadCount());
            const int chunkSize = (n + chunks - 1) / chunks;
            QVector<QFuture<void>> futures;
            futures.reserve(chunks);
            for (int c = 0; c < chunks; ++c) {
                const int start = c * chunkSize;
                const int end = std::min(n, start + chunkSize);
                if (start >= end) break;
                futures.push_back(QtConcurrent::run([&buildTarget, start, end]() {
                    for (int i = start; i < end; ++i) {
                        buildTarget(i);
                    }
                }));
            }
            for (auto &future : futures) future.waitForFinished();
        }

        e = minMaxScaleScores(&karnnNNTargets); ree;

        karnnNNTargetsNorm->reserve(karnnNNTargetsNorm->size() + n);
        for (KarnnNNTarget &target : karnnNNTargets) {
            karnnNNTargetsNorm->push_back(std::move(target));
        }

        ERR_RETURN
    }

    struct NeuralNetworkTrainingFoldInput {
        QPair<QVector<QVector<float>>, QVector<float>> trainingVecs;
        int seed = S_GLOBAL_SETTINGS.NUMBER_OF_THE_BEAST;
    };

    struct NeuralNetworkEnsembleTrainingTask {
        const QVector<QVector<float>> *xData = nullptr;
        const QVector<float> *yData = nullptr;
        const FDRCLassifierNeuralNet *classifier = nullptr;
        int seed = S_GLOBAL_SETTINGS.NUMBER_OF_THE_BEAST;
        int fold = -1;
        int bag = -1;
        int verbosity = 0;
    };

	QPair<Err, FDRCLassifierNeuralNet> trainNeuralNetworkLogic(
        const NeuralNetworkTrainingFoldInput &trainingFoldInput,
		const PythiaParameters &pythiaParameters,
		int batchSize
		) {
	    ERR_INIT
    	FDRCLassifierNeuralNet fdrcLassifierNeuralNet;

	    // baggingSize controls CV tranches; neuralNetEnsembleSize controls
	    // the number of classifiers trained within each held-out fold.
	    e = fdrcLassifierNeuralNet.init(
				pythiaParameters.epochs,
				pythiaParameters.neuralNetEnsembleSize,
				batchSize,
				pythiaParameters.learningRate,
				pythiaParameters.nodesFraction,
				pythiaParameters.focalLossGamma,
				pythiaParameters.threadCount,
				pythiaParameters.neuralNetShuffleEachEpoch
		); rree;

    	e = fdrcLassifierNeuralNet.trainClassifier(
                trainingFoldInput.trainingVecs.first,
                trainingFoldInput.trainingVecs.second,
                trainingFoldInput.seed,
				pythiaParameters.verbosity
				); rree;

    	return {e, fdrcLassifierNeuralNet};
    }

    Err trainNeuralNetwork(
            const PythiaParameters &pythiaParameters,
            const QVector<QVector<KarnnNNTarget>> &karnnNNTargetsNormTranched,
            int seed,
            bool useFoldSpecificSeeds,
            QVector<FDRCLassifierNeuralNet> *fdrcLassifierNeuralNets,
            QVector<QVector<KarnnNNTarget>> *inferenceKarnnVecs
            ) {

        ERR_INIT

    	e = ErrorUtils::isTrue(karnnNNTargetsNormTranched.size() > 1); ree;

    	const int trainingSize = std::accumulate(
    		karnnNNTargetsNormTranched.begin(),
    		karnnNNTargetsNormTranched.end(),
    		0,
    		[](int total, const QVector<KarnnNNTarget> &karnnNNTargets){return total + karnnNNTargets.size();}
    		);

        constexpr int batchSizeMin = 500;
        const int batchSize = std::min(batchSizeMin, std::max(1, static_cast<int>(trainingSize / 100.0)));
        qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed()) << "Batch Size:" << batchSize;

        const int numFolds = karnnNNTargetsNormTranched.size();
        inferenceKarnnVecs->resize(numFolds);
        for (int fold = 0; fold < numFolds; ++fold) {
            (*inferenceKarnnVecs)[fold] = karnnNNTargetsNormTranched.at(fold);
        }

        if (pythiaParameters.parallelNeuralNets) {
            int inputSize = 0;
            for (const QVector<KarnnNNTarget> &foldTargets : karnnNNTargetsNormTranched) {
                if (!foldTargets.isEmpty()) {
                    inputSize = foldTargets.first().scoreVecNormalized.size();
                    break;
                }
            }
            e = ErrorUtils::isAboveThreshold(
                inputSize,
                0,
                ErrorUtilsParam::ExcludeThreshold); ree;
            for (const QVector<KarnnNNTarget> &foldTargets : karnnNNTargetsNormTranched) {
                for (const KarnnNNTarget &target : foldTargets) {
                    e = ErrorUtils::isEqual(target.scoreVecNormalized.size(), inputSize); ree;
                }
            }

            std::vector<std::vector<float>> foldXFlat(static_cast<size_t>(numFolds));
            std::vector<std::vector<float>> foldYFlat(static_cast<size_t>(numFolds));
            std::vector<int64_t> foldNumRows(static_cast<size_t>(numFolds), 0);
            std::vector<int> foldSeeds(static_cast<size_t>(numFolds), S_GLOBAL_SETTINGS.NUMBER_OF_THE_BEAST);

            for (int fold = 0; fold < numFolds; ++fold) {
                foldSeeds[static_cast<size_t>(fold)] = useFoldSpecificSeeds
                    ? seed + fold + 1
                    : S_GLOBAL_SETTINGS.NUMBER_OF_THE_BEAST;
                int64_t rows = 0;
                for (int sourceFold = 0; sourceFold < numFolds; ++sourceFold) {
                    if (fold != sourceFold) {
                        rows += karnnNNTargetsNormTranched.at(sourceFold).size();
                    }
                }
                e = ErrorUtils::isTrue(
                    static_cast<std::uint64_t>(rows)
                        <= std::numeric_limits<std::size_t>::max() / static_cast<std::size_t>(inputSize)
                    ); ree;
                foldNumRows[static_cast<size_t>(fold)] = rows;
                foldXFlat[static_cast<size_t>(fold)].resize(
                    static_cast<size_t>(rows) * static_cast<size_t>(inputSize));
                foldYFlat[static_cast<size_t>(fold)].resize(static_cast<size_t>(rows));
            }

            QVector<QFuture<void>> prepFutures;
            prepFutures.reserve(numFolds);
            for (int fold = 0; fold < numFolds; ++fold) {
                prepFutures.push_back(QtConcurrent::run([&, fold]() {
                    float *xDst = foldXFlat[static_cast<size_t>(fold)].data();
                    float *yDst = foldYFlat[static_cast<size_t>(fold)].data();
                    int64_t writeRow = 0;
                    for (int sourceFold = 0; sourceFold < numFolds; ++sourceFold) {
                        if (fold == sourceFold) {
                            continue;
                        }
                        const QVector<KarnnNNTarget> &sourceTargets
                            = karnnNNTargetsNormTranched.at(sourceFold);
                        for (const KarnnNNTarget &target : sourceTargets) {
                            std::memcpy(
                                xDst + writeRow * inputSize,
                                target.scoreVecNormalized.constData(),
                                static_cast<size_t>(inputSize) * sizeof(float));
                            yDst[writeRow] = get_nn_decoy_label(target);
                            ++writeRow;
                        }
                    }
                }));
            }
            for (auto &future : prepFutures) {
                future.waitForFinished();
            }

            QVector<FDRCLassifierNeuralNet> foldClassifiers(numFolds);
            for (int fold = 0; fold < numFolds; ++fold) {
                e = foldClassifiers[fold].init(
                        pythiaParameters.epochs,
                        pythiaParameters.neuralNetEnsembleSize,
                        batchSize,
                        pythiaParameters.learningRate,
                        pythiaParameters.nodesFraction,
                        pythiaParameters.focalLossGamma,
                        pythiaParameters.threadCount,
                        pythiaParameters.neuralNetShuffleEachEpoch
                        ); ree;
            }

            struct FlatNeuralNetworkEnsembleTrainingTask {
                const std::vector<float> *xFlat = nullptr;
                const std::vector<float> *yFlat = nullptr;
                int64_t numRows = 0;
                int inputSize = 0;
                const FDRCLassifierNeuralNet *classifier = nullptr;
                int seed = S_GLOBAL_SETTINGS.NUMBER_OF_THE_BEAST;
                int fold = -1;
                int bag = -1;
                int verbosity = 0;
            };

            QVector<FlatNeuralNetworkEnsembleTrainingTask> tasks;
            tasks.reserve(numFolds * pythiaParameters.neuralNetEnsembleSize);
            for (int fold = 0; fold < numFolds; ++fold) {
                for (int bag = 0; bag < pythiaParameters.neuralNetEnsembleSize; ++bag) {
                    FlatNeuralNetworkEnsembleTrainingTask task;
                    task.xFlat = &foldXFlat[static_cast<size_t>(fold)];
                    task.yFlat = &foldYFlat[static_cast<size_t>(fold)];
                    task.numRows = foldNumRows[static_cast<size_t>(fold)];
                    task.inputSize = inputSize;
                    task.classifier = &foldClassifiers[fold];
                    task.seed = foldSeeds[static_cast<size_t>(fold)];
                    task.fold = fold;
                    task.bag = bag;
                    task.verbosity = pythiaParameters.verbosity;
                    tasks.push_back(task);
                }
            }

            QThreadPool trainingPool;
            trainingPool.setMaxThreadCount(pythiaParameters.threadCount);
            trainingPool.setExpiryTimeout(-1);

            QVector<QFuture<QPair<Err, CandidateClassifier *>>> futures;
            futures.reserve(tasks.size());
            for (const FlatNeuralNetworkEnsembleTrainingTask &task : tasks) {
                futures.push_back(QtConcurrent::run(
                        &trainingPool,
                        [task]() {
                            return task.classifier->trainSingleNeuralNetFlat(
                                    *task.xFlat,
                                    *task.yFlat,
                                    task.numRows,
                                    task.inputSize,
                                    task.seed,
                                    task.bag,
                                    task.verbosity
                                    );
                        }
                        ));
            }

            QVector<CandidateClassifier *> trainedClassifiers(tasks.size(), nullptr);
            for (int i = 0; i < futures.size(); ++i) {
                const QPair<Err, CandidateClassifier *> result = futures[i].result();
                trainedClassifiers[i] = result.second;
                if (result.first != eNoError && e == eNoError) {
                    e = result.first;
                }
            }
            if (e != eNoError) {
                for (CandidateClassifier *candidateClassifier : trainedClassifiers) {
                    delete candidateClassifier;
                }
                return e;
            }

            for (int i = 0; i < tasks.size(); ++i) {
                e = foldClassifiers[tasks[i].fold].appendCandidateClassifier(trainedClassifiers[i]); ree;
            }
            for (FDRCLassifierNeuralNet &foldClassifier : foldClassifiers) {
                fdrcLassifierNeuralNets->push_back(foldClassifier);
            }
        }
        else {
            QVector<NeuralNetworkTrainingFoldInput> trainingFoldInputs(numFolds);
            for (int i = 0; i < numFolds; ++i) {
                trainingFoldInputs[i].seed = useFoldSpecificSeeds
                    ? seed + i + 1
                    : S_GLOBAL_SETTINGS.NUMBER_OF_THE_BEAST;
                for (int j = 0; j < numFolds; ++j) {
                    if (i == j) {
                        continue;
                    }
                    const QVector<KarnnNNTarget> &targets = karnnNNTargetsNormTranched.at(j);
                    for (const KarnnNNTarget &target : targets) {
                        trainingFoldInputs[i].trainingVecs.first.push_back(target.scoreVecNormalized);
                        trainingFoldInputs[i].trainingVecs.second.push_back(get_nn_decoy_label(target));
                    }
                }
            }
            for (int i = 0; i < numFolds; ++i) {
                const QPair<Err, FDRCLassifierNeuralNet> result = trainNeuralNetworkLogic(
                    trainingFoldInputs[i],
                    pythiaParameters,
                    batchSize
                    );

                e = result.first; ree;
                fdrcLassifierNeuralNets->push_back(result.second);
            }
        }

        ERR_RETURN
    }

    QPair<Err, QVector<float>> predictClassiferScoresLogic(
        const QVector<KarnnNNTarget> &karnnNNTargetsNorm,
        FDRCLassifierNeuralNet *fdrcLassifierNeuralNet,
        bool keepRawPredictionsWhenNoFdrCutoff
        ) {

        ERR_INIT

        QVector<float> predictions;

        const int64_t numRows = karnnNNTargetsNorm.size();
        const int inputSize = numRows > 0
            ? karnnNNTargetsNorm.first().scoreVecNormalized.size()
            : 0;
        e = ErrorUtils::isAboveThreshold(
            inputSize,
            0,
            ErrorUtilsParam::ExcludeThreshold); rree;
        for (const KarnnNNTarget &target : karnnNNTargetsNorm) {
            e = ErrorUtils::isEqual(target.scoreVecNormalized.size(), inputSize); rree;
        }

        std::vector<float> xFlat(
            static_cast<size_t>(numRows) * static_cast<size_t>(inputSize));
        QVector<float> yData;
        yData.resize(static_cast<int>(numRows));
        for (int64_t row = 0; row < numRows; ++row) {
            const KarnnNNTarget &target = karnnNNTargetsNorm.at(static_cast<int>(row));
            const QVector<float> &features = target.scoreVecNormalized;
            std::memcpy(
                xFlat.data() + row * inputSize,
                features.constData(),
                static_cast<size_t>(inputSize) * sizeof(float));
            yData[static_cast<int>(row)] = get_nn_decoy_label(target);
        }

        e = fdrcLassifierNeuralNet->predictBaggedClassifiersFlat(
            xFlat,
            numRows,
            inputSize,
            &predictions
            ); rree;

        // Normalize predictions to a standard range, using a linear transformation
        // that fixes a 1% FDR cutoff and the median of decoy scores (in log space).

        // 1. Compute 1% FDR cutoff

        // Create temporary candidate scores for FDR calculation using QValueSettertron
        QVector<CandidateScores> tempCandidateScores;
        tempCandidateScores.reserve(karnnNNTargetsNorm.size());

        for (int i = 0; i < karnnNNTargetsNorm.size(); ++i) {
            // Create a temporary copy of the candidate with updated classifier score
            CandidateScores tempCs = *karnnNNTargetsNorm[i].candidateScores;
            tempCs.classifierScore = predictions[i];
            tempCandidateScores.push_back(tempCs);
        }

        QVector<CandidateScores*> tempCandidateScoresPntrs;
        std::transform(
            tempCandidateScores.begin(),
            tempCandidateScores.end(),
            std::back_inserter(tempCandidateScoresPntrs),
            [](CandidateScores &cs){return &cs;}
        );

        e = QValueSettertron::setQValueForCandidates(
            QValueSettertron::QValueScoreType::NNClassifierScore,
            &tempCandidateScoresPntrs
        ); rree;

        constexpr double targetFDR = 0.01;
        float fdrCutoff = 0.0f;

        for (const CandidateScores *cs : tempCandidateScoresPntrs) {
            if (!is_nn_decoy(cs) && cs->qValue <= targetFDR) {
                fdrCutoff = std::max(fdrCutoff, static_cast<float>(cs->classifierScore));
            }
        }

        if (fdrCutoff <= 0.0f) {
            if (keepRawPredictionsWhenNoFdrCutoff) {
                qWarning() << "No targets found at 1% FDR threshold, keeping raw neural-net predictions";
                return {e, predictions};
            }

            qWarning() << "No targets found at 1% FDR threshold, using minimum value";
            fdrCutoff = std::numeric_limits<float>::min();
        }

        const int decoyCount = std::count_if(
            tempCandidateScoresPntrs.begin(),
            tempCandidateScoresPntrs.end(),
            [](CandidateScores *cs){ return is_nn_decoy(cs); }
            );

        e = ErrorUtils::isTrue(decoyCount > 0); rree;

        {
            // Sanity check
            const int checkDecoyCount = std::count_if(
                yData.begin(),
                yData.end(),
                [](float y){ return y == 1.0f; }
                );

            e = ErrorUtils::isEqual(decoyCount, checkDecoyCount); rree;
        }

        QVector<float> decoyScores;
        decoyScores.reserve(decoyCount);
        for (int i = 0; i < predictions.size(); ++i) {
            if (yData[i] == 1.0f) {
                decoyScores.push_back(predictions[i]);
            }
        }

        e = ErrorUtils::isEqual(decoyScores.size(), decoyCount); rree;

        const double decoyMedian = MathUtils::median(decoyScores);
        e = ErrorUtils::isTrue(decoyMedian > 0.0); rree;

        const double logCutoff = std::log(fdrCutoff);
        const double logDecoyMedian = std::log(decoyMedian);
        const double denominator = logDecoyMedian - logCutoff;

        e = ErrorUtils::isFalse(MathUtils::tZero(denominator)); rree;

        const double m = 1.0 / denominator;
        const double b = -logCutoff / denominator;

        // 4. Apply linear transformation to predictions:
        //
        //    For each score:
        // a. Convert to log space
        // b. Apply linear transformation
        // c. Convert back from log space
        //
        // Future enhancement: use Eigen to vectorize this operation
        // and employ fused-multiply-add (FMA) intrinsic.

        QVector<float> normPredictions(predictions.size(), 0.0f);

        for (int i = 0; i < predictions.size(); ++i) {
            // Validate prediction value before log transformation
            float prediction = predictions[i];
            if (prediction <= 0.0f) {
                continue;
            }

            double logScore = std::log(prediction);
            double transformedLogScore = m * logScore + b;
            normPredictions[i] = std::exp(transformedLogScore);
        }

        return {e, normPredictions};
    }

    Err predictClassifierScores(
		const QVector<QVector<KarnnNNTarget>> &inferenceKarnnVecs,
        QVector<FDRCLassifierNeuralNet> &fdrcLassifierNeuralNets,
        bool keepRawPredictionsWhenNoFdrCutoff,
        QVector<QVector<float>> *predictions
        ) {

	    ERR_INIT

    	predictions->resize(inferenceKarnnVecs.size());
    	for (int i = 0; i < inferenceKarnnVecs.size(); i++) {
            if (inferenceKarnnVecs[i].isEmpty()) {
                (*predictions)[i].clear();
                continue;
            }

    		const QPair<Err, QVector<float>> result = predictClassiferScoresLogic(
                inferenceKarnnVecs[i],
                &fdrcLassifierNeuralNets[i],
                keepRawPredictionsWhenNoFdrCutoff
    			);
    		e = result.first; ree;
    		(*predictions)[i] = result.second;
    	}

        // const auto applyWeightsBinder = std::bind(
        //     predictClassiferScoresLogic,
        //     std::placeholders::_1,
        //     fdrcLassifierNeuralNet
        //     );

        // QVector<QVector<KarnnNNTarget>> karnnNNTargetsNormVecsTranched;
        // e = ParallelUtils::trancheVectorForParallelizationInOrder(
        //     karnnNNTargetsNorm,
        //     ParallelUtils::numberOfAvailableSystemProcessors(),
        //     0,
        //     &karnnNNTargetsNormVecsTranched
        //     ); ree;
        //
        // QFuture<QPair<Err, QVector<float>>> future = QtConcurrent::mapped(
        //     karnnNNTargetsNormVecsTranched,
        //     applyWeightsBinder
        //     );
        // future.waitForFinished();
        //
        // for (const QPair<Err, QVector<float>> &pr : future) {
        //     e = pr.first; ree;
        //     predictions->append(pr.second);
        // }

        ERR_RETURN
    }

    Err predictClassifierScoresWithAllNets(
        const QVector<KarnnNNTarget> &inferenceKarnnVec,
        QVector<FDRCLassifierNeuralNet> &fdrcLassifierNeuralNets,
        bool keepRawPredictionsWhenNoFdrCutoff,
        QVector<float> *predictions
        ) {

        ERR_INIT

        e = ErrorUtils::isFalse(inferenceKarnnVec.isEmpty()); ree;
        e = ErrorUtils::isFalse(fdrcLassifierNeuralNets.isEmpty()); ree;

        QVector<double> predictionSums(inferenceKarnnVec.size(), 0.0);
        int modelCount = 0;
        for (FDRCLassifierNeuralNet &fdrcLassifierNeuralNet : fdrcLassifierNeuralNets) {
            const QPair<Err, QVector<float>> result = predictClassiferScoresLogic(
                inferenceKarnnVec,
                &fdrcLassifierNeuralNet,
                keepRawPredictionsWhenNoFdrCutoff
                );
            if (result.first != eNoError || result.second.size() != inferenceKarnnVec.size()) {
                continue;
            }

            for (int i = 0; i < result.second.size(); ++i) {
                predictionSums[i] += result.second.at(i);
            }
            ++modelCount;
        }

        predictions->clear();
        predictions->reserve(inferenceKarnnVec.size());
        if (modelCount <= 0) {
            predictions->fill(1.0f, inferenceKarnnVec.size());
            ERR_RETURN
        }

        for (double predictionSum : predictionSums) {
            predictions->push_back(static_cast<float>(predictionSum / modelCount));
        }

        ERR_RETURN
    }

    Err processPredictions(
        const QVector<float> &predictions,
        QVector<KarnnNNTarget> *karnnNNTargetsNorm,
        int foldIndex
    ) {

        ERR_INIT

        if (karnnNNTargetsNorm->isEmpty() && predictions.isEmpty()) {
            ERR_RETURN
        }
        e = ErrorUtils::isFalse(karnnNNTargetsNorm->isEmpty()); ree;
        e = ErrorUtils::isEqual(predictions.size(), karnnNNTargetsNorm->size()); ree;

        for (int i = 0; i < predictions.size(); i++) {
            (*karnnNNTargetsNorm)[i].candidateScores->classifierScore = predictions.at(i);
            (*karnnNNTargetsNorm)[i].candidateScores->classifierFold = foldIndex;
        }

        ERR_RETURN
    }

    Err serialFilterByValue(
        double threshold,
        QVector<CandidateScores*> *candidateScoreses,
        const bool useClassifierScore
        ) {

        ERR_INIT

        e = ErrorUtils::isFalse(candidateScoreses->isEmpty()); ree;

        if (useClassifierScore) {
            PythiaDIAFFWorkflowSharedMethods::sortCandidatePointersClassifierScoreAsc(candidateScoreses);
        }
        else {
            PythiaDIAFFWorkflowSharedMethods::sortCandidatePointersDiscScoreDesc(candidateScoreses);
        }

        int counter = 0;
        for (const CandidateScores *csp : *candidateScoreses) {

            counter++;
            if (csp->qValue >= threshold && !csp->isDecoy && !csp->targetDecoyCandidatePair->isDecoy()) {
                break;
            }
        }

        candidateScoreses->resize(counter);

        ERR_RETURN
    }

    Err filterByQValueThreshold(
        double threshold,
        QVector<CandidateScores*> *candidateScoreses,
        const bool useClassifierScore
        ) {

        ERR_INIT

        e = ErrorUtils::isFalse(candidateScoreses->isEmpty()); ree;

        int writeIndex = 0;
        QSet<TargetDecoyCandidatePair*> acceptedCandidatePairs;
        acceptedCandidatePairs.reserve(candidateScoreses->size());
        for (CandidateScores *csp : *candidateScoreses) {
            if (csp == nullptr
                || csp->targetDecoyCandidatePair == nullptr
                || csp->qValue > threshold) {
                continue;
            }
            acceptedCandidatePairs.insert(csp->targetDecoyCandidatePair);
        }

        for (CandidateScores *csp : *candidateScoreses) {
            if (csp == nullptr
                || csp->targetDecoyCandidatePair == nullptr
                || !acceptedCandidatePairs.contains(csp->targetDecoyCandidatePair)) {
                continue;
            }
            (*candidateScoreses)[writeIndex] = csp;
            ++writeIndex;
        }
        candidateScoreses->resize(writeIndex);

        if (useClassifierScore) {
            PythiaDIAFFWorkflowSharedMethods::sortCandidatePointersClassifierScoreAsc(candidateScoreses);
        }
        else {
            PythiaDIAFFWorkflowSharedMethods::sortCandidatePointersDiscScoreDesc(candidateScoreses);
        }

        ERR_RETURN
    }

		void logNeuralNetStats(const QVector<KarnnNNTarget> &karnnNNTargetsNorm) {
    	const int totalCount = karnnNNTargetsNorm.size();
    	const int decoyCount = static_cast<int>(std::count_if(
				karnnNNTargetsNorm.begin(),
				karnnNNTargetsNorm.end(),
				[](const KarnnNNTarget &kt) { return is_nn_decoy(kt); }
				));

    	qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed())
				 << "target vs decoy count for neural net training"
				 << totalCount - decoyCount << ":" << decoyCount
				 << "total" << totalCount;

// #define WRITE_KARNNN_NORM_TO_FILE
#ifdef WRITE_KARNNN_NORM_TO_FILE
    	e = updateProteinGroupAnnotation(
			m_fastaUri,
			0,
			&candidateScoresTargetsAndDecoysNeuralNet
			); ree;

    	const QString filenameNN = "kareNN_" + QString::number(m_pythiaParameters.threadCount) + ".dat";
    	QFile file(filenameNN);
    	if (!file.open(QIODevice::WriteOnly)) {
    		rrr(eFileError);
    	}

    	QDataStream out(&file);
    	out << karnnNNTargetsNormTrain.size();

    	for (const KarnnNNTarget &kt : karnnNNTargetsNormTrain) {
    		float label = is_nn_decoy(kt) ? 1.0 : 0.0;
    		out << kt.scoreVecNormalized;
    		out << label;
    		out << kt.candidateScores->proteinGroup;
    	}
    	file.close();
#endif
    }

}//namespace
Err PythiaDIAFFWorkflow::applyFragmentCompetition(QVector<CandidateScores*> *candidates) const {
    ERR_INIT
    const int before = candidates->size();
    e = FragmentCompetition::removeCompetingCandidates(
        m_pythiaParameters.competitionEnabled,
        candidates,
        m_pythiaParameters.ionsSharedToReject); ree;
    qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed())
             << "Fragment competition before neural net"
             << "enabled" << m_pythiaParameters.competitionEnabled
             << "minimum_shared_fragments" << m_pythiaParameters.ionsSharedToReject
             << "candidate_rows" << before << "->" << candidates->size();
    ERR_RETURN
}

double PythiaDIAFFWorkflow::classifierScoreBucketKey(double score) {
    const double tol = static_cast<double>(S_GLOBAL_SETTINGS.ROUNDING_PRECISION_DECIMAL);
    return std::isfinite(score) ? std::round(score / tol) : score;
}

bool PythiaDIAFFWorkflow::classifierScoreBucketLess(
        const CandidateScores *left,
        const CandidateScores *right) {
    const double leftBucket = classifierScoreBucketKey(left->classifierScore);
    const double rightBucket = classifierScoreBucketKey(right->classifierScore);
    if (leftBucket != rightBucket) {
        return leftBucket < rightBucket;
    }
    return left->discriminantScore > right->discriminantScore;
}

void PythiaDIAFFWorkflow::deduplicateOverlappingWindowCandidates(
        QVector<CandidateScores*> *candidates,
        bool sortByClassifierScore) {
    if (candidates == nullptr || candidates->isEmpty()) return;
    const int beforeDedup = candidates->size();
    QHash<QString, CandidateScores*> bestByPrecursor;
    bestByPrecursor.reserve(beforeDedup);
    for (CandidateScores *cs : *candidates) {
        if (cs == nullptr || cs->targetDecoyCandidatePair == nullptr) continue;
        const bool isDec = cs->isDecoy || cs->targetDecoyCandidatePair->isDecoy();
        const PeptideStringWithMods origin = cs->targetDecoyCandidatePair->peptideStringWithMods();
        const QString reported = cs->isDecoy ? AminoAcids::mutatePenultimatePeptideResidues(origin) : origin;
        const QString key = (isDec ? QStringLiteral("D|") : QStringLiteral("T|"))
            + origin + "|" + reported + "|"
            + QString::number(cs->targetDecoyCandidatePair->charge());
        CandidateScores *prev = bestByPrecursor.value(key, nullptr);
        bool take = (prev == nullptr);
        if (!take) {
            if (cs->targetKey != prev->targetKey
                && cs->classifierScore <= 0.01
                && prev->classifierScore <= 0.01
                && cs->featuresArray.size() > TargetWindowLocation
                && prev->featuresArray.size() > TargetWindowLocation) {
                const float cd = std::abs(cs->featuresArray.at(TargetWindowLocation));
                const float pd = std::abs(prev->featuresArray.at(TargetWindowLocation));
                take = (std::abs(cd - pd) > 1e-3f) ? (cd < pd) : (cs->classifierScore < prev->classifierScore);
            } else {
                take = (cs->classifierScore < prev->classifierScore);
            }
        }
        if (take) bestByPrecursor.insert(key, cs);
    }
    QSet<CandidateScores*> keepSet;
    keepSet.reserve(bestByPrecursor.size());
    for (CandidateScores *cs : bestByPrecursor) keepSet.insert(cs);
    QVector<CandidateScores*> deduped;
    deduped.reserve(keepSet.size());
    for (CandidateScores *cs : *candidates) {
        if (keepSet.contains(cs)) deduped.push_back(cs);
    }
    *candidates = std::move(deduped);
    if (beforeDedup != candidates->size() && sortByClassifierScore) {
        // Recompute precursor q-values and decoy ratios on the deduplicated candidate list so
        // removed overlapping-window copies do not distort reported FDR.
        const auto isDedupDecoy = [](const CandidateScores *cs) {
            return cs->isDecoy || cs->targetDecoyCandidatePair->isDecoy();
        };
        // Sort and group by a single quantized bucket key so tie blocks and validation share
        // one transitive strict weak ordering.
        std::stable_sort(
            candidates->begin(),
            candidates->end(),
            &PythiaDIAFFWorkflow::classifierScoreBucketLess);
        struct DedupBlock { int begin, end, decoys; double q; };
        std::vector<DedupBlock> blocks;
        int targets = 0;
        int decoys = 0;
        const int nDedup = candidates->size();
        for (int begin = 0; begin < nDedup;) {
            const double bucketKey = classifierScoreBucketKey((*candidates)[begin]->classifierScore);
            int end = begin;
            while (end < nDedup
                   && classifierScoreBucketKey((*candidates)[end]->classifierScore) == bucketKey) {
                isDedupDecoy((*candidates)[end]) ? ++decoys : ++targets;
                ++end;
            }
            blocks.push_back({begin, end, decoys,
                std::min(1.0, (decoys + 1.0) / std::max(targets, 1))});
            begin = end;
        }
        const double totalTargets = static_cast<double>(std::max(targets, 1));
        double q = 1.0;
        for (auto block = blocks.rbegin(); block != blocks.rend(); ++block) {
            q = std::min(q, block->q);
            const double decoyRatio = std::min(1.0, static_cast<double>(block->decoys) / totalTargets);
            for (int idx = block->begin; idx < block->end; ++idx) {
                (*candidates)[idx]->qValue = q;
                (*candidates)[idx]->decoyRatio = decoyRatio;
            }
        }
    }
}

Err PythiaDIAFFWorkflow::applyNeuralNetClassifier(
        const QVector<CandidateScores*> &candidateScoresTargetsAndDecoys,
        const QString &msDataFilePath,
        int seed,
        QVector<CandidateScores*> *candidateScoreClassifier,
        bool *usedDiscriminantFallback
        ) {

    ERR_INIT

    e = ErrorUtils::isNotEmpty(m_candidateScorePairs); ree;
    e = ErrorUtils::isNotEmpty(candidateScoresTargetsAndDecoys); ree;
    if (usedDiscriminantFallback != nullptr) {
        *usedDiscriminantFallback = false;
    }

    QVector<CandidateScores*> candidateScoresTargetsAndDecoysNeuralNet = candidateScoresTargetsAndDecoys;
    QVector<QPair<CandidateScoresTarget*, CandidateScoresDecoy*>> targetDecoyCandidateScorePairsPntrs;

    auto rebuildTargetDecoyCandidateScorePairPointers =
        [&targetDecoyCandidateScorePairsPntrs](QVector<QPair<CandidateScoresTarget, CandidateScoresDecoy>> &candidateScorePairs) {
            targetDecoyCandidateScorePairsPntrs.clear();
            targetDecoyCandidateScorePairsPntrs.reserve(candidateScorePairs.size());
            for (QPair<CandidateScoresTarget, CandidateScoresDecoy> &pr : candidateScorePairs) {
                targetDecoyCandidateScorePairsPntrs.push_back({&pr.first, &pr.second});
            }
        };

    rebuildTargetDecoyCandidateScorePairPointers(m_candidateScorePairs);

    if (m_pythiaParameters.writeFullCandidateDebug) {
        e = writeCandidateScoresDebug(
            candidateScoresTargetsAndDecoysNeuralNet,
            QStringLiteral(".scored_candidates.tsv"),
            m_outputFolderPath,
            msDataFilePath
            ); ree;
    }

    e = filterScoredCandidatesForNeuralNet(
        m_pythiaParameters.minMs2FragCount,
        m_pythiaParameters.neuralNetCandidateLimit,
        false,
        &candidateScoresTargetsAndDecoysNeuralNet
        ); ree;

    qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed())
             << "Analyzing"
             << candidateScoresTargetsAndDecoysNeuralNet.size()
             << "for filtering";

// #define WRITENN
#ifdef WRITENN
    QFile file("/home/anichols/Desktop/scores.csv");
    if (!file.open(QIODevice::WriteOnly | QIODevice::Text)) {

    }

    QTextStream out(&file);

    for (const CandidateScores &cs : m_candidateScores) {
        for (float value : cs.featuresArray) {
            out << value << ",";
        }
        out << "\n";
    }
    file.close();
#endif

// #define WRITE_CANDIDATES_TO_FILE
#ifdef WRITE_CANDIDATES_TO_FILE
    QVector<CandidateScoresReaderRow> candidateScoresReaderRows;
    for (const CandidateScores *cs : candidateScoresTargetsAndDecoysNeuralNet) {
        CandidateScoresReaderRow csrr = CandidateScoresReaderRow::buildCandidateScoresReaderRow(cs);
        candidateScoresReaderRows.push_back(csrr);
    }
    const QString filename = "candidates_" + QString::number(m_pythiaParameters.threadCount) + ".prq";
    e = ParquetReader::write(candidateScoresReaderRows, filename); ree;
#endif

    candidateScoreClassifier->clear();

    QVector<KarnnNNTarget> karnnNNTargetsNorm;
    e = buildKarnnNNTargetsNormalized(
        m_neuralNetFeatures,
        candidateScoresTargetsAndDecoysNeuralNet,
        &karnnNNTargetsNorm
        ); ree;

    logNeuralNetStats(karnnNNTargetsNorm);

    QVector<QVector<KarnnNNTarget>> karnnNNTargetsNormTranched;
    e = buildNeuralNetFamilyTranches(
        karnnNNTargetsNorm,
        m_pythiaParameters.baggingSize,
        &karnnNNTargetsNormTranched
        ); ree;

    QVector<FDRCLassifierNeuralNet> fdrClassifierNeuralNets;
    QVector<QVector<KarnnNNTarget>> inferenceKarnnVecs;
    e = trainNeuralNetwork(
        m_pythiaParameters,
        karnnNNTargetsNormTranched,
        seed,
        false,
        &fdrClassifierNeuralNets,
        &inferenceKarnnVecs
        ); ree;

    qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed()) << "Inference start";
    QVector<QVector<float>> predictions;
    e = predictClassifierScores(
        inferenceKarnnVecs,
        fdrClassifierNeuralNets,
        false,
        &predictions
        ); ree;
    qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed()) << "Inference end";

    for (int i = 0; i < predictions.size(); i++) {
        processPredictions(predictions[i], &inferenceKarnnVecs[i], i); ree;
    }

	// #define WRITE_RESULTS_TO_FILE
#ifdef WRITE_RESULTS_TO_FILE
    QVector<CandidateScoresReaderRow> candidateScoresReaderRowsResults;
    for (const CandidateScores *cs : candidateScoresTargetsAndDecoysNeuralNet) {
        CandidateScoresReaderRow csrr = CandidateScoresReaderRow::buildCandidateScoresReaderRow(cs);
        candidateScoresReaderRowsResults.push_back(csrr);
    }
    const QString filenameResults = "results_" + QString::number(m_pythiaParameters.threadCount) + ".prq";
    e = ParquetReader::write(candidateScoresReaderRowsResults, filenameResults); ree;
#endif

    e = QValueSettertron::setQValueForCandidates(
        QValueSettertron::QValueScoreType::NNClassifierScore,
        &targetDecoyCandidateScorePairsPntrs,
        false,
        false,
        0.0
        ); ree

    *candidateScoreClassifier = candidateScoresTargetsAndDecoysNeuralNet;

    if (m_pythiaParameters.writeFullCandidateDebug) {
        e = writeCandidateScoresDebug(
            candidateScoresTargetsAndDecoysNeuralNet,
            QStringLiteral(".nn_candidates.tsv"),
            m_outputFolderPath,
            msDataFilePath
            ); ree;
    }

    constexpr double fdrQValThreshold = 0.5;
    e = serialFilterByValue(
        fdrQValThreshold,
        candidateScoreClassifier,
        true
        ); ree;

    ERR_RETURN
}


Err PythiaDIAFFWorkflow::updateProteinGroupAnnotation(
        const QString &fastaFilePath,
        int targetCountBelowFDRThresholdOnePercent,
        QVector<CandidateScores*> *candidateScores
        ) {

    ERR_INIT

    qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed()) << "Annotating" << candidateScores->size() << "PSMs";

    e = ErrorUtils::isFalse(candidateScores->isEmpty()); ree;

    FastaReader fastaReader;
    e = fastaReader.parseFastaFile(fastaFilePath); ree;

    const QVector<FastaEntry> fastaEntries = fastaReader.fastaEntries().values().toVector();

    QVector<QVector<FastaEntry>> fastaEntriesTranched;
    e = ParallelUtils::trancheVectorForParallelization(
        fastaEntries,
        m_pythiaParameters.threadCount,
        &fastaEntriesTranched
        ); ree;

    SequenceSubstringSearchomatic sequenceSubstringSearchomatic;
    e = sequenceSubstringSearchomatic.init(fastaEntries); ree;

    QStringList searchSequences;
    std::transform(
        candidateScores->begin(),
        candidateScores->end(),
        std::back_inserter(searchSequences),
        [](CandidateScores *cs){return cs->targetDecoyCandidatePair->peptideString();}
        );

    QVector<QString> proteinGroupsAll;
    e = sequenceSubstringSearchomatic.findProteinGroups(searchSequences, &proteinGroupsAll); ree;
    e = ErrorUtils::isEqual(
        proteinGroupsAll.size(),
        candidateScores->size()
        ); ree;

    for (int i = 0; i < proteinGroupsAll.size(); i++) {
        if (is_nn_decoy(candidateScores->at(i))) {
            QStringList proteinGroupSplit = proteinGroupsAll.at(i).split(";");
            for (QString &pg : proteinGroupSplit) {
                pg = pg.replace('>', ">decoy_");
            }

            const QString updatedProteinGroup = proteinGroupSplit.join(";");
            (*candidateScores)[i]->proteinGroup = updatedProteinGroup;
            continue;
        }

        (*candidateScores)[i]->proteinGroup = proteinGroupsAll.at(i);
    }

//TODO delete this after dev is done.
#define REPORT_ENTRAP
#ifdef REPORT_ENTRAP

    QVector<CandidateScores*> candidateScoresCopy = *candidateScores;

    int counter = 0;
    int decoys = 0;
    int entrap = 0;
    int fmrCorrectCount = 0;

    PythiaDIAFFWorkflowSharedMethods::sortCandidatePointersDiscScoreDesc(&candidateScoresCopy);

    for (CandidateScores *cs : candidateScoresCopy) {
        counter++;

        if (decoys/static_cast<double>(counter) >= 0.01) {
            break;
        }

        if (is_nn_decoy(cs)) {
            decoys++;
            continue;
        }

        if (!cs->proteinGroup.contains("_HUMAN")
            && !cs->isDecoy
            && cs->proteinGroup.contains("_ARATH")
            && !cs->proteinGroup.isEmpty()
            ) {
            entrap++;
            }

        if (entrap / static_cast<double>(counter) < 0.01) {
            fmrCorrectCount++;
        }
    }
    qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed())
            << "By Discriminant Score:"
            << "Alt:" << targetCountBelowFDRThresholdOnePercent
            << "| Counter:" << counter
            << "| Decoys:" <<  decoys
            << "| Entrap:" << entrap
            << "| Counter FMR Corrected:" << fmrCorrectCount
            << "| Entrap%:" << entrap / static_cast<double>(counter);

    m_resultsSummary.psmCountLDA = counter;
    m_resultsSummary.decoyCountLDA = decoys;
    m_resultsSummary.entrapCountLDA = entrap;
    m_resultsSummary.psmCountCorrectedFMRLDA = fmrCorrectCount;
    m_resultsSummary.eFDRLDA = entrap / static_cast<double>(counter);

    PythiaDIAFFWorkflowSharedMethods::sortCandidatePointersClassifierScoreAsc(&candidateScoresCopy);

    counter = 0;
    decoys = 0;
    entrap = 0;
    fmrCorrectCount = 0;

    for (CandidateScores *cs : candidateScoresCopy) {
        counter++;

        if (decoys/static_cast<double>(counter) >= 0.01) {
            break;
        }

        if (is_nn_decoy(cs)) {
            decoys++;
            continue;
        }

        if (!cs->proteinGroup.contains("_HUMAN")
            && !cs->isDecoy
            && cs->proteinGroup.contains("_ARATH")
            && !cs->proteinGroup.isEmpty()
            ) {
            entrap++;
            }

        if (entrap / static_cast<double>(counter) < 0.01) {
            fmrCorrectCount++;
        }
    }
    qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed())
            << "By Classifier Score:"
            << "Alt:" << targetCountBelowFDRThresholdOnePercent
            << "| Counter:" << counter
            << "| Decoys:" <<  decoys
            << "| Entrap:" << entrap
            << "| Counter FMR Corrected:" << fmrCorrectCount
            << "| Entrap%:" << entrap / static_cast<double>(counter);

    m_resultsSummary.altPSMCountNeuralNet = targetCountBelowFDRThresholdOnePercent;
    m_resultsSummary.psmCountNeuralNet = counter;
    m_resultsSummary.decoyCountNeuralNet = decoys;
    m_resultsSummary.entrapCountNeuralNet = entrap;
    m_resultsSummary.psmCountCorrectedFMRNeuralNet = fmrCorrectCount;
    m_resultsSummary.eFDRNeuralNet = entrap / static_cast<double>(counter);
#endif

    qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed()) << "Annotation finished";

    ERR_RETURN
}

void PythiaDIAFFWorkflow::filterDecoysOrNot(QVector<CandidateScores*> *candidateScoreClassifierPntrs) const {

    if (!m_pythiaParameters.reportDecoys) {

        const auto terminatorLogicFDRFilter
            = [&](CandidateScores *cs){return cs->qValue > m_pythiaParameters.percentFDR / 100.0;};

        const auto terminator = std::remove_if(
                candidateScoreClassifierPntrs->begin(),
                candidateScoreClassifierPntrs->end(),
                terminatorLogicFDRFilter
                );

        candidateScoreClassifierPntrs->erase(terminator, candidateScoreClassifierPntrs->end());
    }
    else {

        int counter = 0;
        int decoyCounter = 0;
        for (const CandidateScores *candidateScores : *candidateScoreClassifierPntrs) {

            counter++;
            if (is_nn_decoy(candidateScores)) {
                decoyCounter++;
            }

            if (
                constexpr double fdrThreshold = 0.5;
                decoyCounter / static_cast<double>(counter) >= fdrThreshold
                ) {
                break;
            }
        }

        candidateScoreClassifierPntrs->resize(counter);
    }
}

// namespace {
//
//     struct SpectrumCentricParallelInput {
//         MzTargetKey mzTargetKey;
//         QVector<CandidateScores*> candidateScoresPntrs;
//         QMap<ScanNumber, ScanPoints*> diaTargetFrame;
//         PythiaParameters pythiaParameters;
//         MsCalibratomatic msCalibratomatic;
//         QMap<ScanNumber, ScanTime> scanNumberVsScanTime;
//     };
//
//     Err buildSpectrumCentricParallelInput(
//         const QMap<MzTargetKey, QVector<CandidateScores*>> &mzTargetKeyVsCandidateScoresPointers,
//         const QMap<MzTargetKey, QMap<ScanNumber, ScanPoints*>> &diaTargetFrames,
//         const MsCalibratomatic &msCalibratomatic,
//         const PythiaParameters &pythiaParameters,
//         const QMap<ScanNumber, ScanTime> &scanNumberVsScanTime,
//         QVector<SpectrumCentricParallelInput> *spectrumCentricParallelInputs
//         ) {
//
//         ERR_INIT
//         e = ErrorUtils::isNotEmpty(mzTargetKeyVsCandidateScoresPointers); ree;
//         e = ErrorUtils::isNotEmpty(diaTargetFrames); ree;
//
//         for(auto it = mzTargetKeyVsCandidateScoresPointers.begin(); it != mzTargetKeyVsCandidateScoresPointers.end(); ++it) {
//             SpectrumCentricParallelInput spectrumCentricParallelInput;
//             spectrumCentricParallelInput.mzTargetKey = it.key();
//             spectrumCentricParallelInput.candidateScoresPntrs = it.value();
//             spectrumCentricParallelInput.msCalibratomatic = msCalibratomatic;
//             spectrumCentricParallelInput.pythiaParameters = pythiaParameters;
//             spectrumCentricParallelInput.scanNumberVsScanTime = scanNumberVsScanTime;
//
//             e = ErrorUtils::contains(spectrumCentricParallelInput.mzTargetKey, diaTargetFrames); ree;
//             spectrumCentricParallelInput.diaTargetFrame = diaTargetFrames.value(spectrumCentricParallelInput.mzTargetKey);
//             spectrumCentricParallelInputs->push_back(spectrumCentricParallelInput);
//         }
//
//         ERR_RETURN
//     }
//
//     QPair<Err, QVector<QPair<CandidateScores*, DeconvolvotronResult>>> spectrumCentricParallelLogic(const SpectrumCentricParallelInput &scpi) {
//
//         ERR_INIT
//
//         e = ErrorUtils::isNotEmpty(scpi.candidateScoresPntrs); rree;
//         e = ErrorUtils::isNotEmpty(scpi.diaTargetFrame); rree;
//         e = ErrorUtils::isNotEmpty(scpi.mzTargetKey); rree;
//
//         QElapsedTimer et;
//         et.start();
//
//         SpectrumCentricMzTargetFrameSearch spectrumCentricMzTargetFrameSearch;
//         e = spectrumCentricMzTargetFrameSearch.init(
//             scpi.pythiaParameters,
//             scpi.msCalibratomatic,
//             scpi.diaTargetFrame,
//             scpi.candidateScoresPntrs,
//             scpi.scanNumberVsScanTime
//             ); rree;
//
//         QVector<QPair<CandidateScores*, DeconvolvotronResult>> candidateScoresPntrsVsScore;
//         e = spectrumCentricMzTargetFrameSearch.assignIdsToScans(&candidateScoresPntrsVsScore); rree;
//
//         qDebug() << "Processed MzTargetKey" << scpi.mzTargetKey << et.elapsed() << "mSec";
//
//         return {e, candidateScoresPntrsVsScore};
//     }
//
// }//namespace
// Err PythiaDIAFFWorkflow::spectrumCentricSearch(
//     const QVector<CandidateScores*> &candidateScoresPntrs,
//     const MsCalibratomatic &msCalibratomatic,
//     const MsReaderPointerAcc *msReaderPointerAcc
//     ) const {
//
//     ERR_INIT
//     e = ErrorUtils::isNotEmpty(m_targetDecoyPairPntrs); ree;
//
//     QMap<MzTargetKey, QVector<CandidateScores*>> mzTargetKeyVsCandidateScoresPntrs;
//     for (CandidateScores *cs : candidateScoresPntrs) {
//         mzTargetKeyVsCandidateScoresPntrs[cs->targetKey].push_back(cs);
//     }
//
//     QMap<MzTargetKey, QMap<ScanNumber, ScanPoints*>> diaTargetFrames;
//     e = msReaderPointerAcc->ptr->collateMS2MzTargetFrames(&diaTargetFrames); ree;
//
//     QVector<SpectrumCentricParallelInput> spectrumCentricParallelInputs;
//     e = buildSpectrumCentricParallelInput(
//         mzTargetKeyVsCandidateScoresPntrs,
//         diaTargetFrames,
//         msCalibratomatic,
//         m_pythiaParameters,
//         msReaderPointerAcc->ptr->getScanNumberVsScanTime(),
//         &spectrumCentricParallelInputs
//         ); ree;
//
// #define PARALLEL_DCON
// #ifdef PARALLEL_DCON
//     QFuture<QPair<Err, QVector<QPair<CandidateScores*, DeconvolvotronResult>>>> futures = QtConcurrent::mapped(
//         spectrumCentricParallelInputs,
//         spectrumCentricParallelLogic
//         ); ree;
//     futures.waitForFinished();
//
//     for (const QPair<Err, QVector<QPair<CandidateScores*, DeconvolvotronResult>>> &res : futures) {
//         e = res.first; ree;
//         const QVector<QPair<CandidateScores*, DeconvolvotronResult>> &prs = res.second;
//     }
// #else
//     for (const SpectrumCentricParallelInput &inp : spectrumCentricParallelInputs) {
//         QPair<Err, QVector<QPair<CandidateScores*, DeconvolvotronResult>>> res = spectrumCentricParallelLogic(inp); ree;
//         e = res.first; ree;
//         qDebug() << res.second.size() << "SDLFKDJSL";
//     }
// #endif
//
//     ERR_RETURN
// }
