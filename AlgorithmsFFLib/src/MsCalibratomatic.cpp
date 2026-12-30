//
// Created by anichols on 4/16/23.
//

#include "MsCalibratomatic.h"

#include "EigenUtils.h"
#include "ErrorUtils.h"
#include "ParquetReader.h"
#include "SqlUtils.h"
#include "XYMappermatic.h"

#include <algorithm>
#include <cmath>
#include <vector>

//#define USE_SPLINES

MsCalibratomatic::MsCalibratomatic()
: m_mzStDevMS1(-1.0)
, m_mzStDevMS2(-1.0)
, m_scanTimeStd(-1.0)
, m_ionMobilityStd(-1.0)
, m_isInitRT(false)
, m_isInitMS1(false)
, m_isInitMS2(false)
, m_isInitIM(false)
, m_polynomialOrderMassCal(2)
{}

void MsCalibratomatic::setPythiaParameters(const PythiaParameters &pythiaParameters) {
    m_params = pythiaParameters;
}

namespace {

    enum class MetricType {
        IRT,
        IIM
    };

    Err generateMetricsXYMapperMetrics(
            const QVector<QPair<XVal, YVal>> &data,
            int verbosity,
            int binning,
            MetricType metricType,
            double *stDevMetricDiff
            ) {

        ERR_INIT
        e = ErrorUtils::isNotEmpty(data); ree;

        constexpr double testFraction = 0.2;
        const int seed = S_GLOBAL_SETTINGS.NUMBER_OF_THE_BEAST;

        QVector<QPair<XVal, YVal>> trainingData;
        QVector<QPair<XVal, YVal>> testData;
        e = MathUtils::trainTestSplit(
                data,
                testFraction,
                seed,
                &trainingData,
                &testData
                ); ree;

        XYMappermatic mapperMetrics;
        e = mapperMetrics.setBinning(binning); ree;
        e = mapperMetrics.init(trainingData); ree;

        QVector<QPair<double, double>> actualVsPredicted;
        QVector<double> diffs;
        for (const QPair<XVal, YVal> &pr : testData) {

            double yPredicted;
            e = mapperMetrics.predictY(pr.first, &yPredicted);
            actualVsPredicted.push_back({pr.second, yPredicted});
            diffs.push_back({pr.second - yPredicted});
        }

        const QPair<QVector<double>, QVector<double>> actualVsPredictedUnzipped
                                            = ParallelUtils::unZip(actualVsPredicted);

        const float pearsonsCorr = MathUtils::calculatePearsonCoefficient(
            actualVsPredictedUnzipped.first,
            actualVsPredictedUnzipped.second
            );

        const double rmse = MathUtils::rmse(actualVsPredicted);
        const double mean = MathUtils::mean(diffs);
        const double rawStDev = MathUtils::stDev(diffs);
        double stDev = rawStDev;
        if (metricType == MetricType::IRT && diffs.size() >= 20) {
            std::vector<double> sortedDiffs(diffs.begin(), diffs.end());
            const std::size_t mid = sortedDiffs.size() / 2;
            std::nth_element(sortedDiffs.begin(), sortedDiffs.begin() + static_cast<std::ptrdiff_t>(mid), sortedDiffs.end());
            const double med = sortedDiffs[mid];
            std::vector<double> absDevs;
            absDevs.reserve(sortedDiffs.size());
            for (double d : diffs) {
                absDevs.push_back(std::abs(d - med));
            }
            const std::size_t p99Idx = std::min(absDevs.size() - 1, static_cast<std::size_t>(std::floor(0.99 * static_cast<double>(absDevs.size() - 1))));
            std::nth_element(absDevs.begin(), absDevs.begin() + static_cast<std::ptrdiff_t>(p99Idx), absDevs.end());
            const double cappedStDev = absDevs[p99Idx] / 2.0;
            if (cappedStDev > 0.0 && cappedStDev < stDev) {
                stDev = cappedStDev;
            }
        }

        if (verbosity > 0) {
            if (metricType == MetricType::IRT) {
                qDebug()
                << qPrintable(S_GLOBAL_TIMER.elapsed())
                << "iRT Cal Metrics: rmse:" << rmse
                << "| mean:" << mean
                << "| stDev:" << stDev
                << "| R^2:" << pearsonsCorr
                << "| Training set:" << trainingData.size()
                << "| Test set:" << testData.size();
            }
            else {
                qDebug()
                << qPrintable(S_GLOBAL_TIMER.elapsed())
                << "iIM Cal Metrics: rmse" << rmse
                << "| mean:" << mean
                << "| stDev:" << stDev
                << "| R^2:" << pearsonsCorr
                << "| Training set:" << trainingData.size()
                << "| Test set:" << testData.size();
            }
        }

        *stDevMetricDiff = stDev;

        ERR_RETURN
    }

} //namespace
Err MsCalibratomatic::buildRTMapper(const QVector<MsCalibarationReaderRow> &msCalibarationReaderRows) {

    ERR_INIT

    e = ErrorUtils::isNotEmpty(msCalibarationReaderRows); ree;

    const auto insertLogicIRT = [](const MsCalibarationReaderRow &r){
        return QPair(r.iRTPredicted, r.scanTime);
    };
    QVector<QPair<XVal, YVal>> dataIRT;
    dataIRT.reserve(msCalibarationReaderRows.size());
    std::transform(
            msCalibarationReaderRows.begin(),
            msCalibarationReaderRows.end(),
            std::back_inserter(dataIRT),
            insertLogicIRT
            );

	const auto insertLogicScanTime = [](const MsCalibarationReaderRow &r){
		return QPair(r.scanTime, r.iRTPredicted);
	};
    QVector<QPair<XVal, YVal>> dataScanTime;
    dataScanTime.reserve(msCalibarationReaderRows.size());
    std::transform(
            msCalibarationReaderRows.begin(),
            msCalibarationReaderRows.end(),
            std::back_inserter(dataScanTime),
            insertLogicScanTime
            );

    e = generateMetricsXYMapperMetrics(
        dataIRT,
        m_params.verbosity,
        m_params.rtBinning,
        MetricType::IRT,
        &m_scanTimeStd
        ); ree;

    e = m_iRTtoScanTimeMapper.setBinning(m_params.rtBinning); ree;
    e = m_iRTtoScanTimeMapper.init(dataIRT); ree;
    e = m_scanTimeToIRTMapper.setBinning(m_params.rtBinning); ree;
	e = m_scanTimeToIRTMapper.init(dataScanTime); ree;
    e = ErrorUtils::isTrue(m_scanTimeStd > 0.0); ree;

    if (m_params.verbosity > 0) {
        qDebug() << "scanTimeStDev" << m_scanTimeStd << "seconds";
    }
    m_isInitRT = true;

    ERR_RETURN
}

Err MsCalibratomatic::buildIMMapper(const QVector<MsCalibarationReaderRow> &msCalibarationReaderRows) {

    ERR_INIT

    e = ErrorUtils::isNotEmpty(msCalibarationReaderRows); ree;

    const auto insertLogicIIM = [](const MsCalibarationReaderRow &r){
        return QPair(r.iMPredicted, r.driftTime);
    };

    QVector<QPair<XVal, YVal>> dataIIM;
    dataIIM.reserve(msCalibarationReaderRows.size());
    std::transform(
            msCalibarationReaderRows.begin(),
            msCalibarationReaderRows.end(),
            std::back_inserter(dataIIM),
            insertLogicIIM
            );

    const auto terminatorLogic = [](const QPair<XVal, YVal> &p){return p.second < 0.0;};
    const auto terminator = std::remove_if(dataIIM.begin(), dataIIM.end(), terminatorLogic);
    dataIIM.erase(terminator, dataIIM.end());

    constexpr int minIIMTrainingSamples = 10;
    if (dataIIM.size() < minIIMTrainingSamples) {
        ERR_RETURN
    }

    e = generateMetricsXYMapperMetrics(
        dataIIM,
        m_params.verbosity,
        m_params.imBinning,
        MetricType::IIM,
        &m_ionMobilityStd
        ); ree;

    e = m_iIMtoScanTimeMapper.setBinning(m_params.imBinning); ree;
    e = m_iIMtoScanTimeMapper.init(dataIIM); ree;

    QVector<QPair<XVal, YVal>> dataScanTimeToIIM;
    dataScanTimeToIIM.reserve(dataIIM.size());
    std::transform(
        dataIIM.begin(),
        dataIIM.end(),
        std::back_inserter(dataScanTimeToIIM),
        [](const QPair<XVal, YVal> &p) { return qMakePair(p.second, p.first); }
        );
    e = m_scanTimeToIIMMapper.setBinning(m_params.imBinning); ree;
    e = m_scanTimeToIIMMapper.init(dataScanTimeToIIM); ree;
    e = ErrorUtils::isTrue(m_ionMobilityStd > 0.0); ree;

    if (m_params.verbosity > 0) {
        qDebug() << "ionMobilityStDev" << m_ionMobilityStd;
    }
    m_isInitIM = true;

    ERR_RETURN
}

namespace {

    struct Inp {
        double mzSearched = -1.0;
        double mzFound = -1.0;
        double stDev = -1.0;
        double ppm = -1.0;
        double intensity = -1.0;
    };

    Err buildMzCalData(
            const QVector<MsCalibarationReaderRow> &msCalibarationReaderRows,
            int verbosity,
            QVector<Inp> *inputs
            ) {

        ERR_INIT

        e = ErrorUtils::isNotEmpty(msCalibarationReaderRows); ree;

        int c = 0;
        for (const MsCalibarationReaderRow &row : msCalibarationReaderRows){

            const QVector<float> &mzSearchedVec = row.mzSearchedVec;
            const QVector<float> &mzFoundMeanVec = row.mzFoundMeanVec;
            const QVector<float> &mzFoundStDevVec = row.mzFoundStDevVec;
            const QVector<float> &intensityFoundMaxVec = row.intensityFoundMaxVec;

            e = ErrorUtils::isEqual(mzSearchedVec.size(), mzFoundMeanVec.size()); ree;
            e = ErrorUtils::isEqual(mzSearchedVec.size(), mzFoundStDevVec.size()); ree;
            e = ErrorUtils::isEqual(mzSearchedVec.size(), intensityFoundMaxVec.size()); ree;

            for (int i = 0; i < mzFoundMeanVec.size(); i++) {
                Inp inp;
                inp.mzFound = mzFoundMeanVec.at(i);
                inp.mzSearched = mzSearchedVec.at(i);
                inp.stDev = std::max(mzFoundStDevVec.at(i), std::numeric_limits<float>::min());
                inp.intensity = intensityFoundMaxVec.at(i);

                constexpr float minIntensity = 1;
                if (inp.mzFound < 1 || inp.intensity <= minIntensity) {
                    continue;
                }

                inp.ppm = 1e6 * (inp.mzFound - inp.mzSearched) / inp.mzSearched;
                inputs->push_back(inp);
            }
        }

        if (verbosity > 0) {
            qDebug() << inputs->size() << "points for mz recalibration";

        }
        ERR_RETURN
    }

    Err removeMassOutliers(
        int verbosity,
        QVector<Inp> *inp
        ) {

        ERR_INIT

        e = ErrorUtils::isNotEmpty(*inp); ree;

        QVector<double> ppms;
        ppms.reserve(inp->size());
        std::transform(
                inp->begin(),
                inp->end(),
                std::back_inserter(ppms),
                [](const Inp &i){return i.ppm;}
                );

        QVector<double> stDevs;
        stDevs.reserve(inp->size());
        std::transform(
                inp->begin(),
                inp->end(),
                std::back_inserter(stDevs),
                [](const Inp &i){return i.stDev;}
        );

        const double ppmMean = MathUtils::mean(ppms);
        const double ppmStDev = MathUtils::stDev(ppms);
        const auto ppmsMinMax = std::minmax_element(ppms.begin(), ppms.end());

        const double stDevMean = MathUtils::mean(stDevs);
        const double stDevMedian = MathUtils::median(stDevs);
        const double stDevStDev = MathUtils::stDev(stDevs);
        const auto stDevsMinMax = std::minmax_element(stDevs.begin(), stDevs.end());

        if (verbosity > 0) {
            qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed()) << "ppmMeanAll" << ppmMean << "ppmStDevAll"
                    << ppmStDev << "ppmMinAll" << *ppmsMinMax.first << "ppmMaxAll" << *ppmsMinMax.second;
            qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed()) << "stDevMeanAll" << stDevMean << "stDevMeanAll" << stDevStDev
                    << "stDevMinAll" << *stDevsMinMax.first << "stDevMaxAll" << *stDevsMinMax.second;
        }

        constexpr int ppmStDevMultiplier = 3;
        const auto terminatorLogic = [&](const Inp &i){

            const double ppmTol = ppmStDev * ppmStDevMultiplier;
            const double ppmLo = ppmMean - ppmTol;
            const double ppmHi = ppmMean + ppmTol;
            const bool ppmOutOfRange = i.ppm < ppmLo || i.ppm > ppmHi;

            const bool stDevOutOfRange = i.stDev > stDevMedian;

            return ppmOutOfRange || stDevOutOfRange;
        };

        const auto terminator = std::remove_if(inp->begin(), inp->end(), terminatorLogic);

        inp->erase(terminator, inp->end());

        ERR_RETURN
    }

    void filterTop70PercentByIntensity(QVector<Inp> *inp) {

        std::sort(
            inp->rbegin(),
            inp->rend(),
            [](const Inp &l, const Inp &r){return l.intensity < r.intensity;}
            );

        const int cutoff70Percent = static_cast<int>(std::round(inp->size() * 0.7));
        inp->resize(cutoff70Percent);
    }

    Err generateMetricsMzReCal(
            const QVector<Inp> &inputs,
            int polynomialOrder,
            int verbosity,
            double *stDevMz,
            QVector<double> *calibrationCurveCoEffs
    ) {

        ERR_INIT
        e = ErrorUtils::isNotEmpty(inputs); ree;

        const double testFraction = 0.2;
        const int seed = S_GLOBAL_SETTINGS.NUMBER_OF_THE_BEAST;

        QVector<Inp> trainingData;
        QVector<Inp> testData;
        e = MathUtils::trainTestSplit(
                inputs,
                testFraction,
                seed,
                &trainingData,
                &testData
        ); ree;

        Eigen::MatrixX<double> mat(trainingData.size(), 2);
        for (int i = 0; i < trainingData.size(); i++) {
            const Inp &inp = trainingData.at(i);
            mat.coeffRef(i, 0) = inp.mzSearched;
            mat.coeffRef(i, 1) = inp.ppm;
        }
        EigenUtils::fitPolynomialQRDecomposition(
            mat,
            polynomialOrder,
            calibrationCurveCoEffs
            );

        QVector<QPair<double, double>> actualVsPredicted;

        QVector<double> ppmOriginals;
        QVector<double> ppmReCals;
        for (const Inp &inp : testData) {

            double ppmPredicted = 0.0;
            for (int i = 0; i < calibrationCurveCoEffs->size(); i++) {
                ppmPredicted += calibrationCurveCoEffs->at(i) * std::pow(inp.mzSearched, i);
            }

            const double massCorrection = MathUtils::calculatePPM(inp.mzSearched, ppmPredicted);
            const double mzSearchCorrected = inp.mzSearched + massCorrection;

            actualVsPredicted.push_back({inp.mzFound, mzSearchCorrected});
            const double ppmRecal = 1e6 * (mzSearchCorrected - inp.mzFound) / inp.mzFound;

            ppmOriginals.push_back(inp.ppm);
            ppmReCals.push_back(ppmRecal);
        }

        const double rmse = MathUtils::rmse(actualVsPredicted);
        const double meanOriginal = MathUtils::mean(ppmOriginals);
        const double stDevOriginal = MathUtils::stDev(ppmOriginals);
        const double meanReCal = MathUtils::mean(ppmReCals);
        const double stDevReCal = MathUtils::stDev(ppmReCals);

        if (verbosity > 0) {
            qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed()) << "Mz Cal Metrics: rmse" << rmse;
            qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed()) << "meanOG PPM" << meanOriginal << "stDevOG PPM" << stDevOriginal;
            qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed()) << "meanReCal PPM" << meanReCal << "stDevReCal PPM" << stDevReCal;
        }

        *stDevMz = stDevReCal;

        ERR_RETURN
    }

    Err buildMzCalibrationCurve(
        const QVector<MsCalibarationReaderRow> &msCalibarationReaderRows,
        int polynomialOrder,
        int verbosity,
        double *mzStDev,
        QVector<double> *calibrationCurveCoEffs
        ) {

        ERR_INIT

        e = ErrorUtils::isNotEmpty(msCalibarationReaderRows); ree;

        //TODO figure out how to tighten this up.  StDev doesn't change implying that this algo is simply shifting everything.

        QVector<Inp> inputs;
        e = buildMzCalData(msCalibarationReaderRows, verbosity, &inputs); ree;
        filterTop70PercentByIntensity(&inputs);
        e = removeMassOutliers(verbosity, &inputs); ree;

        e = generateMetricsMzReCal(
            inputs,
            polynomialOrder,
            verbosity,
            mzStDev,
            calibrationCurveCoEffs
            ); ree;

        ERR_RETURN
    }

}//namespace
Err MsCalibratomatic::setMassCalibrationCoeffs(
    const QVector<MsCalibarationReaderRow> &msCalibarationReaderRows,
    const MSLevelEnum &msLevelEnum
    ) {

    ERR_INIT

    e = ErrorUtils::isNotEmpty(msCalibarationReaderRows); ree;

    if (msLevelEnum == MSLevelEnum::MS1) {

        e = buildMzCalibrationCurve(
            msCalibarationReaderRows,
            m_polynomialOrderMassCal,
            m_params.verbosity,
            &m_mzStDevMS1,
            &m_calibrationCurveCoeffsMS1
        ); ree;

        if (m_params.verbosity > 0) {
            qDebug() << "mzStDevMS1" << m_mzStDevMS1;
        }

        e = ErrorUtils::isTrue(m_mzStDevMS1 > 0.0); ree;

        m_isInitMS1 = true;

        ERR_RETURN
    }

    e = buildMzCalibrationCurve(
        msCalibarationReaderRows,
        m_polynomialOrderMassCal,
        m_params.verbosity,
        &m_mzStDevMS2,
        &m_calibrationCurveCoeffsMS2
    ); ree;

    m_calibrationCurveCoEffsAll.push_back(m_calibrationCurveCoeffsMS2);

    if (m_params.verbosity > 0) {
        qDebug() << "mzStDevMS2" << m_mzStDevMS2;
    }
    e = ErrorUtils::isTrue(m_mzStDevMS2 > 0.0); ree;

    m_isInitMS2 = true;

    ERR_RETURN
}

Err MsCalibratomatic::recalibrateScanPoints(
        const MSLevelEnum &msLevel,
        const QMap<ScanNumber, ScanPoints*> &scanNumberVsScanPoints
        ) const {

    ERR_INIT

    if (msLevel == MSLevelEnum::MS2) {
        e = ErrorUtils::isNotEmpty(m_calibrationCurveCoeffsMS2); ree;
    }
    else {
        e = ErrorUtils::isNotEmpty(m_calibrationCurveCoeffsMS1); ree;
    }

    const QVector<double> calibrationCoeffs = msLevel
            == MSLevelEnum::MS2 ? m_calibrationCurveCoeffsMS2 : m_calibrationCurveCoeffsMS1;

    for (auto it = scanNumberVsScanPoints.begin(); it != scanNumberVsScanPoints.end(); it++) {

        ScanPoints *scanPoints = it.value();

        for (ScanPoint &sp : *scanPoints) {

            double ppmAdjustment = 0.0;
            for (int i = 0; i < calibrationCoeffs.size(); i++) {
                ppmAdjustment += calibrationCoeffs.at(i) * std::pow(sp.x(), i);
            }

            const double massCorrection = MathUtils::calculatePPM(static_cast<double>(sp.x()), ppmAdjustment);
            sp.rx() += static_cast<float>(massCorrection) * -1;
        }
    }

    ERR_RETURN
}

Err MsCalibratomatic::recalibrateScanPoints(
        const MSLevelEnum &msLevel,
        QMap<ScanNumber, ScanPoints> *scanNumberVsScanPoints
        ) const {

    ERR_INIT

    if (msLevel == MSLevelEnum::MS2) {
        e = ErrorUtils::isNotEmpty(m_calibrationCurveCoeffsMS2); ree;
    }
    else {
        e = ErrorUtils::isNotEmpty(m_calibrationCurveCoeffsMS1); ree;
    }

    const QVector<double> calibrationCoeffs = msLevel
                    == MSLevelEnum::MS2 ? m_calibrationCurveCoeffsMS2 : m_calibrationCurveCoeffsMS1;

    for (auto it = scanNumberVsScanPoints->begin(); it != scanNumberVsScanPoints->end(); it++) {

        ScanPoints &scanPoints = it.value();

        for (ScanPoint &sp : scanPoints) {

            double ppmAdjustment = 0.0;
            for (int i = 0; i < calibrationCoeffs.size(); i++) {
                ppmAdjustment += calibrationCoeffs.at(i) * std::pow(sp.x(), i);
            }

            const double massCorrection = MathUtils::calculatePPM(static_cast<double>(sp.x()), ppmAdjustment);
            sp.rx() += static_cast<float>(massCorrection) * -1;
        }
    }

    ERR_RETURN
}

Err MsCalibratomatic::recalibrateScanPoint(
    const MSLevelEnum& msLevel,
    float mzVal,
    float* mzValRecal
    ) const {

    ERR_INIT

    if (msLevel == MSLevelEnum::MS2) {
        e = ErrorUtils::isNotEmpty(m_calibrationCurveCoeffsMS2); ree;
    }
    else {
        e = ErrorUtils::isNotEmpty(m_calibrationCurveCoeffsMS1); ree;
    }

    const QVector<double> calibrationCoeffs = msLevel
                    == MSLevelEnum::MS2 ? m_calibrationCurveCoeffsMS2 : m_calibrationCurveCoeffsMS1;

    double mzRecal = 0.0f;
    for (int i = 0; i < calibrationCoeffs.size(); i++) {
        mzRecal += calibrationCoeffs.at(i) * std::pow(mzVal, i);
    }
    *mzValRecal = static_cast<float>(mzRecal);

    ERR_RETURN
}

float MsCalibratomatic::mzStDevMS1() const {
    return m_mzStDevMS1;
}

float MsCalibratomatic::mzStDevMS2() const {
    return m_mzStDevMS2;
}

float MsCalibratomatic::scanTimeStDev(float nStdDevs /* = 1.0 */) const {
    return static_cast<float>(m_scanTimeStd) * nStdDevs;
}

float MsCalibratomatic::ionMobilityStDev(float nStdDevs /* = 1.0 */) const {
    return static_cast<float>(m_ionMobilityStd) * nStdDevs;
}

Err MsCalibratomatic::predictScanTime(float iRT, float *predictedScanTime) const {
    ERR_INIT

    double predictedScanTimeDouble;
    e = m_iRTtoScanTimeMapper.predictY(static_cast<double>(iRT), &predictedScanTimeDouble); ree;
    *predictedScanTime = static_cast<float>(predictedScanTimeDouble);

    ERR_RETURN
}

Err MsCalibratomatic::predictIonMobility(float iIM, float *predictedIonMobility) const {
    ERR_INIT

    double predictedIonMobilityDouble;
    e = m_iIMtoScanTimeMapper.predictY(static_cast<double>(iIM), &predictedIonMobilityDouble); ree;
    *predictedIonMobility = static_cast<float>(predictedIonMobilityDouble);

    ERR_RETURN
}

Err MsCalibratomatic::predictIRT(float scanTime, float *predictedIRT) const {
	ERR_INIT

	double predictedIRTDouble;
	e = m_scanTimeToIRTMapper.predictY(static_cast<double>(scanTime), &predictedIRTDouble); ree;
	*predictedIRT = static_cast<float>(predictedIRTDouble);

	ERR_RETURN
}

Err MsCalibratomatic::predictEmpiricalIonMobility(
    float driftTime,
    float *empiricalIonMobility
    ) const {
    ERR_INIT

    double empiricalIonMobilityDouble;
    e = m_scanTimeToIIMMapper.predictY(static_cast<double>(driftTime), &empiricalIonMobilityDouble); ree;
    *empiricalIonMobility = static_cast<float>(empiricalIonMobilityDouble);

    ERR_RETURN
}

bool MsCalibratomatic::isInitRT() const {
    return m_isInitRT;
}

bool MsCalibratomatic::isInitIM() const {
    return m_isInitIM;
}

bool MsCalibratomatic::isInitCalMS1() const {
    return m_isInitMS1;
}

bool MsCalibratomatic::isInitCalMS2() const {
    return m_isInitMS2;
}

Err MsCalibratomatic::setCalibrationCoeffsUsingAllMeans() {

    ERR_INIT

    e = ErrorUtils::isNotEmpty(m_calibrationCurveCoEffsAll); ree;

    constexpr int addBiasUnit = 1;
    QVector<double> calibrationCoeffsMeans(m_polynomialOrderMassCal + addBiasUnit, 0.0);

    QVector<double> coeffsMeans;
    for (const QVector<double> &coeffs : m_calibrationCurveCoEffsAll) {
        coeffsMeans.push_back(MathUtils::mean(coeffs));
    }

    const int ogCoeffsSize = m_calibrationCurveCoEffsAll.size();
    if (constexpr int minCoeffsSizeToCut = 3; coeffsMeans.size() > minCoeffsSizeToCut) {
        const double coeffMean = MathUtils::mean(coeffsMeans);
        const double coeffStDev = MathUtils::stDev(coeffsMeans);

        const auto terminatorLogic = [coeffMean, coeffStDev](const QVector<double> &m) {
            constexpr double stDevMultiplier = 1.5;
            return std::abs(MathUtils::mean(m) - coeffMean) > coeffStDev * stDevMultiplier;
        };

        const auto terminator = std::remove_if(
            m_calibrationCurveCoEffsAll.begin(),
            m_calibrationCurveCoEffsAll.end(),
            terminatorLogic
            );

        m_calibrationCurveCoEffsAll.erase(terminator, m_calibrationCurveCoEffsAll.end());
    }

    if (m_params.verbosity >= 0) {
        qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed())
                 << "Using" << m_calibrationCurveCoEffsAll.size()
                 << "of"
                 << ogCoeffsSize
                 << "for calibration curve averaging";
    }

    for (const QVector<double> &coeffs : m_calibrationCurveCoEffsAll) {

        if (m_params.verbosity >= 1) {
            qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed())
                << coeffs
                << "Mean:"
                << MathUtils::mean(coeffs)
                << "StDev:"
                << MathUtils::stDev(coeffs);
        }

        for (int i = 0; i < coeffs.size(); i++) {
            calibrationCoeffsMeans[i] += coeffs.at(i);
        }
    }

    for (int i = 0; i < calibrationCoeffsMeans.size(); i++) {
        calibrationCoeffsMeans[i] /= m_calibrationCurveCoEffsAll.size();
    }

    m_calibrationCurveCoeffsMS2 = calibrationCoeffsMeans;

    if (m_params.verbosity >= 0) {
        qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed())
        << "Mass calibration coeffs MS2"
        << m_calibrationCurveCoeffsMS2;
    }

    ERR_RETURN
}

void MsCalibratomatic::setScanTimeStDev(double val) {
    m_scanTimeStd = val;
    if (m_params.verbosity >= 0) {
        qDebug()
        << qPrintable(S_GLOBAL_TIMER.elapsed())
        << "ScanTimeStDev has been set to:"
        << scanTimeStDev()
        << "seconds";

        qDebug()
        << qPrintable(S_GLOBAL_TIMER.elapsed())
        << "ScanTimeStDev x"
        << m_params.scanTimeWindowStDevs
        << ":"
        << scanTimeStDev(m_params.scanTimeWindowStDevs)
        << "seconds";
    }
}

void MsCalibratomatic::setIonMobilityStDev(double val) {
    m_ionMobilityStd = val;
    qDebug()
    << qPrintable(S_GLOBAL_TIMER.elapsed())
    << "IonMobilityStDev has been set to:"
    << ionMobilityStDev()
    << "mSec";

    qDebug()
    << qPrintable(S_GLOBAL_TIMER.elapsed())
    << "IonMobilityStDev x"
    << m_params.imWindowStdDevs
    << ":"
    << ionMobilityStDev(m_params.imWindowStdDevs)
    << "mSec";
}

void MsCalibratomatic::setMzStDevMS2(double val) {
    m_mzStDevMS2 = val;
    if (m_params.verbosity > 0) {
        qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed()) << "MzStdDevMS2 has been set to:" << m_mzStDevMS2;
    }
}
