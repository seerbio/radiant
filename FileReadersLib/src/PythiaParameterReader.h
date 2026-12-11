//
// Created by Drucifer on 12/4/2021.
//

#ifndef PYTHIAPARAMETERREADER_H
#define PYTHIAPARAMETERREADER_H

#include "AminoAcids.h"
#include "Error.h"
#include "FileReadersLib_Exports.h"
#include "ImHandlingMode.h"


using namespace Error;

namespace PythiaParameterReaderConstants {

    extern const QString FILEREADERSLIB_EXPORTS kGeneral;
    extern const QString FILEREADERSLIB_EXPORTS kThreadCount;
    extern const QString FILEREADERSLIB_EXPORTS kMaxScoringWindowsInFlight;
    extern const QString FILEREADERSLIB_EXPORTS kVerbosity;
    extern const QString FILEREADERSLIB_EXPORTS kWriteRadiantDIA;
    extern const QString FILEREADERSLIB_EXPORTS kWriteFullCandidateDebug;
    extern const QString FILEREADERSLIB_EXPORTS kUseLazyLoading;
    extern const QString FILEREADERSLIB_EXPORTS kReannotate;
    extern const QString FILEREADERSLIB_EXPORTS kShortReport;
    extern const QString FILEREADERSLIB_EXPORTS kAnalysisScanTimeMin;
    extern const QString FILEREADERSLIB_EXPORTS kAnalysisScanTimeMax;

    extern const QString FILEREADERSLIB_EXPORTS kLibraryParams;
    extern const QString FILEREADERSLIB_EXPORTS kChargeStateMin;
    extern const QString FILEREADERSLIB_EXPORTS kChargeStateMax;
    extern const QString FILEREADERSLIB_EXPORTS kMzMinMS2;
    extern const QString FILEREADERSLIB_EXPORTS kMzMaxMS2;
    extern const QString FILEREADERSLIB_EXPORTS kPeptideLengthMin;
    extern const QString FILEREADERSLIB_EXPORTS kPeptideLengthMax;
    extern const QString FILEREADERSLIB_EXPORTS kTrancheSizeMax;
    extern const QString FILEREADERSLIB_EXPORTS kUseAlternativeDecoys;

    extern const QString FILEREADERSLIB_EXPORTS kMS1Params;
    extern const QString FILEREADERSLIB_EXPORTS kPrecursorExtractionWindowThomsons;
    extern const QString FILEREADERSLIB_EXPORTS kMS1ExtractionWidthPPM;
    extern const QString FILEREADERSLIB_EXPORTS kMS1ExtractionWidthPPMOverride;
    extern const QString FILEREADERSLIB_EXPORTS kMS1IntensityMinForScoring;
    extern const QString FILEREADERSLIB_EXPORTS kAlignMs1ScanTimes;

    extern const QString FILEREADERSLIB_EXPORTS kMS2Params;
    extern const QString FILEREADERSLIB_EXPORTS kFilterLengthIntegration;
    extern const QString FILEREADERSLIB_EXPORTS kFilterLengthMS2;
    extern const QString FILEREADERSLIB_EXPORTS kCompetitionEnabled;
    extern const QString FILEREADERSLIB_EXPORTS kIonsSharedToReject;
    extern const QString FILEREADERSLIB_EXPORTS kPostNeuralNetSharedFragments;
    extern const QString FILEREADERSLIB_EXPORTS kMS2ExtractionWidthPPM;
    extern const QString FILEREADERSLIB_EXPORTS kMS2ExtractionWidthPPMOverride;
    extern const QString FILEREADERSLIB_EXPORTS kMinMs2FragCount;
    extern const QString FILEREADERSLIB_EXPORTS kMainMinSimultaneousFragments;
    extern const QString FILEREADERSLIB_EXPORTS kScanTimeWindowStDevs;
    extern const QString FILEREADERSLIB_EXPORTS kImWindowStdDevs;
    extern const QString FILEREADERSLIB_EXPORTS kSubtractShadows;
    extern const QString FILEREADERSLIB_EXPORTS kSmoothCountMS2;
    extern const QString FILEREADERSLIB_EXPORTS kStopThresholdFractionMS2;
    extern const QString FILEREADERSLIB_EXPORTS kPeakDifferenceThresholdFraction;
    extern const QString FILEREADERSLIB_EXPORTS kCalibrationTrainingVolume;
    extern const QString FILEREADERSLIB_EXPORTS kPeakCenter;
    extern const QString FILEREADERSLIB_EXPORTS kTimsTargetedMs2IonMobilityWindow;

    extern const QString FILEREADERSLIB_EXPORTS kTopNIntegrations;
    extern const QString FILEREADERSLIB_EXPORTS kMaxAnchorColumnIndex;

    extern const QString FILEREADERSLIB_EXPORTS kFdrParams;
    extern const QString FILEREADERSLIB_EXPORTS kPercentFDR;
    extern const QString FILEREADERSLIB_EXPORTS kReportDecoys;

    extern const QString FILEREADERSLIB_EXPORTS kPeakIntegrationParams;
    extern const QString FILEREADERSLIB_EXPORTS kFilterLength;
    extern const QString FILEREADERSLIB_EXPORTS kSmoothCount;
    extern const QString FILEREADERSLIB_EXPORTS kSigma;
    extern const QString FILEREADERSLIB_EXPORTS kSignalToNoiseRatio;
    extern const QString FILEREADERSLIB_EXPORTS kStopThresholdFraction;

    extern const QString FILEREADERSLIB_EXPORTS kFeatureFinderParams;
    extern const QString FILEREADERSLIB_EXPORTS kMinScanCount;
    extern const QString FILEREADERSLIB_EXPORTS kSkipScanCount;

    extern const QString FILEREADERSLIB_EXPORTS kRtBinning;
    extern const QString FILEREADERSLIB_EXPORTS kImBinning;

    extern const QString FILEREADERSLIB_EXPORTS kNeuralNetParams;
    extern const QString FILEREADERSLIB_EXPORTS kEpochs;
    extern const QString FILEREADERSLIB_EXPORTS kBaggingSize;
    extern const QString FILEREADERSLIB_EXPORTS kNeuralNetEnsembleSize;
    extern const QString FILEREADERSLIB_EXPORTS kLearningRate;
    extern const QString FILEREADERSLIB_EXPORTS kNodesFraction;
    extern const QString FILEREADERSLIB_EXPORTS kFocalLossGamma;
    extern const QString FILEREADERSLIB_EXPORTS kNeuralNetShuffleEachEpoch;
    extern const QString FILEREADERSLIB_EXPORTS kNeuralNetCandidateLimit;
	extern const QString FILEREADERSLIB_EXPORTS kParallelNeuralNets;
    extern const QString FILEREADERSLIB_EXPORTS kImHandlingMode;


}

// Shared by direct parameter construction and radiantConfig parsing.
namespace PythiaParameterDefaults {

    inline constexpr double kMS1IntensityMinForScoring = 0.0;
    inline constexpr bool kAlignMs1ScanTimes = true;
    inline constexpr int kPostNeuralNetSharedFragments = 2;
    inline constexpr float kImWindowStdDevs = 6.0f;
    inline constexpr int kMaxAnchorColumnIndex = 6;
    inline constexpr bool kReportDecoys = true;
    inline constexpr int kPeakFilterLength = 3;
    inline constexpr double kPeakSigma = 1.0;
    inline constexpr double kPeakSignalToNoiseRatio = 2.0;
    inline constexpr int kPeakSmoothCount = 1;
    inline constexpr int kMinScanCount = 3;
    inline constexpr int kSkipScanCount = 3;
    inline constexpr int kEpochs = 24;
    inline constexpr int kBaggingSize = 4;
    inline constexpr bool kNeuralNetShuffleEachEpoch = true;

}

struct PythiaParameters{

    //[General]
    int threadCount = 8;
    int maxScoringWindowsInFlight = 0; // 0 = threadCount, -1 = unbounded.
    int verbosity = 0;
    bool writeRadiantDIA = true;
    bool writeFullCandidateDebug = false;
    bool reannotate = false;
    bool useLazyLoading = false;
    ImHandlingMode imHandlingMode = ImHandlingMode::Centroid;
    bool optimizeMode = false;
    bool shortReport = false;
    double analysisScanTimeMin = -1.0; // seconds
    double analysisScanTimeMax = -1.0; // seconds

    //[LibraryParams]
    int chargeStateMin = -1;
    int chargeStateMax = -1;
    double mzMinMS2 = 300.0;
    double mzMaxMS2 = 1999.0;
    int peptideLengthMin = 7;
    int peptideLengthMax = 30;
    int trancheSizeMax = 2e4;
    bool useAlternativeDecoys = false;

    //[MS1Params]
    double ms1ExtractionWidthPPM = 20.0;
    double ms1ExtractionWidthPPMOverride = -1.0;
    double ms1IntensityMinForScoring = PythiaParameterDefaults::kMS1IntensityMinForScoring;
    double precursorExtractionWindowThomsons = 0.0;
    bool alignMs1ScanTimes = PythiaParameterDefaults::kAlignMs1ScanTimes;

    //[MS2Params]
    int filterLengthIntegration = 5;
    int filterLengthMS2 = 3;
    bool competitionEnabled = true;
    int ionsSharedToReject = 4;
    // Zero disables post-NN physical competition and confidence recalculation.
    int postNeuralNetSharedFragments = PythiaParameterDefaults::kPostNeuralNetSharedFragments;
    double ms2ExtractionWidthPPM = 20.0;
    double ms2ExtractionWidthPPMOverride = -1.0;
    int minMs2FragCount = 2;
    int mainMinSimultaneousFragments = 4;
    int rtBinning = 20;
    int imBinning = 20;
    float scanTimeWindowStDevs = 3;
    float imWindowStdDevs = PythiaParameterDefaults::kImWindowStdDevs;
    bool subtractShadows = true;
    int smoothCountMS2 = 1;
    float stopThresholdFractionMS2 = 0.65;
    float peakDifferenceFractionThreshold = 0.1;

    int topNIntegrations = 10;
    int maxAnchorColumnIndex = PythiaParameterDefaults::kMaxAnchorColumnIndex;
    int calibrationTrainingVolume = 1000;
    int peakCenter = -1;
    float timsTargetedMs2IonMobilityWindow = 0.06f;

    //[FdrParams]
    double percentFDR = 1.0;
    bool reportDecoys = PythiaParameterDefaults::kReportDecoys;

    //[PeakIntegrationParams]
    int filterLength = PythiaParameterDefaults::kPeakFilterLength;
    double sigma = PythiaParameterDefaults::kPeakSigma;
    double signalToNoiseRatio = PythiaParameterDefaults::kPeakSignalToNoiseRatio;
    int smoothCount = PythiaParameterDefaults::kPeakSmoothCount;
    float stopThresholdFraction = 0.65;

    //[FeatureFinder]
    int minScanCount = PythiaParameterDefaults::kMinScanCount;
    int skipScanCount = PythiaParameterDefaults::kSkipScanCount;

    //[NeuralNet]
    int epochs = PythiaParameterDefaults::kEpochs;
    int baggingSize = PythiaParameterDefaults::kBaggingSize;
    int neuralNetEnsembleSize = 3;
    float learningRate = 0.003;
    double nodesFraction = 0.5;
    float focalLossGamma = 0.0;
    bool neuralNetShuffleEachEpoch = PythiaParameterDefaults::kNeuralNetShuffleEachEpoch;
    int neuralNetCandidateLimit = 50000;
	bool parallelNeuralNets = false;

    [[nodiscard]] bool isValid() const {

        if (maxScoringWindowsInFlight < -1) {
            print();
            qDebug() << maxScoringWindowsInFlight
                     << PythiaParameterReaderConstants::kMaxScoringWindowsInFlight;
            return false;
        }

        if (chargeStateMin > chargeStateMax) {
            print();
            qDebug()
            << chargeStateMin
            << chargeStateMax
            << PythiaParameterReaderConstants::kChargeStateMin
            << "greater than"
            << PythiaParameterReaderConstants::kChargeStateMax;

            return false;
        }
        if (chargeStateMin < 1) {
            print();
            qDebug() << chargeStateMin << PythiaParameterReaderConstants::kChargeStateMin;
            return false;
        }
        if (chargeStateMax < 1) {
            print();
            qDebug() << chargeStateMax << PythiaParameterReaderConstants::kChargeStateMax;
            return false;
        }
        if (ms2ExtractionWidthPPM < 0) {
            print();
            qDebug() << ms2ExtractionWidthPPM << PythiaParameterReaderConstants::kMS2ExtractionWidthPPM;
            return false;
        }

        if (postNeuralNetSharedFragments != 0
            && (postNeuralNetSharedFragments < 2 || postNeuralNetSharedFragments > 12)) {
            print();
            qDebug() << postNeuralNetSharedFragments
                     << PythiaParameterReaderConstants::kPostNeuralNetSharedFragments;
            return false;
        }

        if (competitionEnabled && (ionsSharedToReject < 2 || ionsSharedToReject > 12)) {
            print();
            qDebug() << ionsSharedToReject
                     << PythiaParameterReaderConstants::kIonsSharedToReject;
            return false;
        }

        if (topNIntegrations <= 0) {
            print();
            qDebug() << topNIntegrations << PythiaParameterReaderConstants::kTopNIntegrations;
            return false;
        }

        if (maxAnchorColumnIndex <= 0) {
            print();
            qDebug() << maxAnchorColumnIndex << PythiaParameterReaderConstants::kMaxAnchorColumnIndex;
            return false;
        }

    	if (baggingSize <= 1) {
    		print();
    		qDebug() << baggingSize << PythiaParameterReaderConstants::kBaggingSize;
    		return false;
    	}

        if (neuralNetEnsembleSize < 1) {
            print();
            qDebug() << neuralNetEnsembleSize << PythiaParameterReaderConstants::kNeuralNetEnsembleSize;
            return false;
        }

        if (mainMinSimultaneousFragments < 3 || mainMinSimultaneousFragments > 12) {
            print();
            qDebug() << mainMinSimultaneousFragments
                     << PythiaParameterReaderConstants::kMainMinSimultaneousFragments;
            return false;
        }

        return true;
    }

    void print() const {
        qDebug() << QStringLiteral("** Pythia Parameters **************************");

        qDebug() << qPrintable("***") << PythiaParameterReaderConstants::kGeneral << qPrintable("***");
        qDebug() << qPrintable(PythiaParameterReaderConstants::kThreadCount) << threadCount;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kMaxScoringWindowsInFlight)
                 << maxScoringWindowsInFlight;
        qDebug() << qPrintable(PythiaParameterReaderConstants:: kVerbosity) << verbosity;
        qDebug() << qPrintable(PythiaParameterReaderConstants:: kWriteRadiantDIA) << writeRadiantDIA;
        qDebug() << qPrintable(PythiaParameterReaderConstants:: kWriteFullCandidateDebug) << writeFullCandidateDebug;
        qDebug() << qPrintable(PythiaParameterReaderConstants:: kUseLazyLoading) << useLazyLoading;
        qDebug() << qPrintable(PythiaParameterReaderConstants:: kImHandlingMode) << imHandlingModeToString(imHandlingMode);
        qDebug() << qPrintable(PythiaParameterReaderConstants:: kReannotate) << reannotate;
        qDebug() << qPrintable(PythiaParameterReaderConstants:: kShortReport) << shortReport;
        qDebug() << qPrintable(PythiaParameterReaderConstants:: kAnalysisScanTimeMin) << analysisScanTimeMin;
        qDebug() << qPrintable(PythiaParameterReaderConstants:: kAnalysisScanTimeMax) << analysisScanTimeMax;

        qDebug() << qPrintable("***") << PythiaParameterReaderConstants::kLibraryParams << qPrintable("***");
        qDebug() << qPrintable(PythiaParameterReaderConstants::kChargeStateMin) << chargeStateMin;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kChargeStateMax) << chargeStateMax;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kMzMinMS2) << mzMinMS2;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kMzMaxMS2) << mzMaxMS2;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kPeptideLengthMin) << peptideLengthMin;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kPeptideLengthMax) << peptideLengthMax;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kTrancheSizeMax) << trancheSizeMax;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kUseAlternativeDecoys) << useAlternativeDecoys;

        qDebug() << qPrintable("***") << PythiaParameterReaderConstants::kMS1Params << qPrintable("***");
        qDebug() << qPrintable(PythiaParameterReaderConstants::kPrecursorExtractionWindowThomsons) << precursorExtractionWindowThomsons;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kMS1ExtractionWidthPPM) << ms1ExtractionWidthPPM;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kMS1ExtractionWidthPPMOverride) << ms1ExtractionWidthPPMOverride;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kMS1IntensityMinForScoring) << ms1IntensityMinForScoring;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kAlignMs1ScanTimes) << alignMs1ScanTimes;

        qDebug() << qPrintable("***") << PythiaParameterReaderConstants::kMS2Params << qPrintable("***");
        qDebug() << qPrintable(PythiaParameterReaderConstants::kCalibrationTrainingVolume) << calibrationTrainingVolume;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kFilterLengthIntegration) << filterLengthIntegration;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kFilterLengthMS2) << filterLengthMS2;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kCompetitionEnabled) << competitionEnabled;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kIonsSharedToReject) << ionsSharedToReject;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kPostNeuralNetSharedFragments) << postNeuralNetSharedFragments;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kMS2ExtractionWidthPPM) << ms2ExtractionWidthPPM;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kMS2ExtractionWidthPPMOverride) << ms2ExtractionWidthPPMOverride;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kMinMs2FragCount) << minMs2FragCount;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kMainMinSimultaneousFragments) << mainMinSimultaneousFragments;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kMaxAnchorColumnIndex) << maxAnchorColumnIndex;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kRtBinning) << rtBinning;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kImBinning) << imBinning;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kScanTimeWindowStDevs) << scanTimeWindowStDevs;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kImWindowStdDevs) << imWindowStdDevs;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kSmoothCountMS2) << smoothCountMS2;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kStopThresholdFractionMS2) << stopThresholdFractionMS2;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kPeakDifferenceThresholdFraction) << peakDifferenceFractionThreshold;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kSubtractShadows) << subtractShadows;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kTopNIntegrations) << topNIntegrations;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kPeakCenter) << peakCenter;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kTimsTargetedMs2IonMobilityWindow) << timsTargetedMs2IonMobilityWindow;

        qDebug() << qPrintable("***") << PythiaParameterReaderConstants::kFdrParams << qPrintable("***");
        qDebug() << qPrintable(PythiaParameterReaderConstants::kPercentFDR) << percentFDR;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kReportDecoys) << reportDecoys;

        qDebug() << qPrintable("***") << PythiaParameterReaderConstants::kPeakIntegrationParams << qPrintable("***");
        qDebug() << qPrintable(PythiaParameterReaderConstants::kFilterLength) << filterLength;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kSmoothCount) << smoothCount;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kSigma) << sigma;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kSignalToNoiseRatio) << signalToNoiseRatio;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kStopThresholdFraction) << stopThresholdFraction;

        qDebug() << qPrintable("***") << PythiaParameterReaderConstants::kFeatureFinderParams << qPrintable("***");
        qDebug() << qPrintable(PythiaParameterReaderConstants::kMinScanCount) << minScanCount;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kSkipScanCount) << skipScanCount;

        qDebug() << qPrintable("***") << PythiaParameterReaderConstants::kNeuralNetParams << qPrintable("***");
        qDebug() << qPrintable(PythiaParameterReaderConstants::kEpochs) << epochs;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kBaggingSize) << baggingSize;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kNeuralNetEnsembleSize) << neuralNetEnsembleSize;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kLearningRate) << learningRate;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kNodesFraction) << nodesFraction;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kFocalLossGamma) << focalLossGamma;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kNeuralNetShuffleEachEpoch) << neuralNetShuffleEachEpoch;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kNeuralNetCandidateLimit) << neuralNetCandidateLimit;
        qDebug() << qPrintable(PythiaParameterReaderConstants::kParallelNeuralNets) << parallelNeuralNets;

        qDebug() << QStringLiteral("**********************************************");
    }
};


class FILEREADERSLIB_EXPORTS PythiaParameterReader {

public:

    PythiaParameterReader() = default;
    ~PythiaParameterReader() = default;

    static PythiaParameters genericPythiaParametersForTests();

    static Err buildPythiaParameters(
            const QString &pythiaParametersFilePath,
            PythiaParameters *pythiaParameters
    );

};


#endif //PYTHIAPARAMETERREADER_H
