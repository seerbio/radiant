//
// Created by Drucifer on 3/21/2022.
//

#ifndef GLOBALSETTINGS_H
#define GLOBALSETTINGS_H

#include "UtilsLib_Exports.h"

#include "ErrorUtils.h"
#include "PointFF.h"
#include "ParallelUtils.h"

#include <QElapsedTimer>
#include <QPointF>
#include <QString>
#include <QVector>

using namespace Error;

using Coors = QVector<double>;
using CosineSimSum = double;
using DecoyRatio = double;
using DiscScore = double;
using FeaturesArray = QVector<float>;
using FeaturesArrayDecoys = QVector<float>;
using FeaturesArrayTargets = QVector<float>;
using FilePath = QString;
using FragLibIonPeptideId = int;
using FrameIndex = int;
using FrequencyPercent = double;
using Id = int;
using IdStr = QString;
using Index = int;
using Intensity = float;
using IonIndex = int;
using IonLabel = QString;
using IonLabels = QStringList;
using IonMobilityIndex = int;
using IonType = QString;
using IRT = float;
using IsolationWindowKey = QString;
using ModificationMass = double;
using MonoOffset = int;
using MsLevel = int;
using MzHashed = int;
using MZION = double;
using MzMin = float;
using MzMax = float;
using MzTargetKey = QString;
using NominalMzMass = int;
using Occurrence = int;
using PeakIntegrationIndexes = QPair<int, int>;
using PeptideId = int;
using PeptideSequenceChargeKey = QString;
using PeptideSequenceWithModsChargeAndTargetKey = QString;
using PeptideString = QString;
using DiffPPM = double;
using ProteinId = int;
using ProteinSequence = QString;
using QValue = double;
using ReScore = double;
using ResidueIndex = int;
using ScanNumber = int;
using ScanNumberIndex = int;
using ScanPoint = PointFF;
using ScanPoints = QVector<ScanPoint>;
using ScanTime = float; // seconds
using Score = double;
using TandemScansIndex = int;
using TARGETMZ = double;
using Tranche = int;
using MzTargetKey = QString;
using UniqueHashedMzAndTarget = QString;
using Value = double;
using XVal = double;
using YVal = double;

namespace UniModNamespace {

    const extern QHash<QChar, float> iRtAdjustments;
    const extern QMap<QString, double> uniModNameVsModificationMass;
}


class UTILSLIB_EXPORTS GlobalSettings {

public:

    const QString AAs = "GAVLIFMPWSCTYHKRQENDXBUJOZ";
    const QString MutateAAto = "LLLVVLLLLTSSSSLLNDQEBXXXXX";

    const QChar COMMA = ',';
    const QString DOT_CACHE = QStringLiteral(".cache");
    const QString DOT_CAL = QStringLiteral(".cal");
    const QString DOT_CSV = QStringLiteral(".csv");
    const QString DOT_FASTA = QStringLiteral(".fasta");
    const QString DOT_FAS = QStringLiteral(".fas");
    const QString DOT_FRAGLIB_DF = QStringLiteral(".fragLibDF");
    const QString DOT_FRAGLIB_FF = QStringLiteral(".fragLibFF");
    const QString DOT_LIB = QStringLiteral(".lib");
    const QString DOT_MAT = QStringLiteral(".mat");
    const QString DOT_PRQ_DF = QStringLiteral(".prqDF");
    const QString DOT_PRQ_FF = QStringLiteral(".prqFF");
    const QString DOT_PEPLIB = QStringLiteral(".pepLib");
    const QString DOT_PARQUET = QStringLiteral(".parquet");
    const QString DOT_PSM = QStringLiteral(".psm");
    const QString DOT_SPECLIB = QStringLiteral(".speclib");
    const QString DOT_TSV = QStringLiteral(".tsv");
    const QString FAILED_SHUFFLE = QStringLiteral("Failed Shuffle");
    const int HASHING_PRECISION = 3;
    const double ISO_DIFF = 1.003355;
    const int MAX_CHARGE_TANDEM_DEISOTOPING = 2;
    const QChar MODIFICATION_INTERNAL_SEP = '|';
    const QString MODIFICATION_STRING_FORMAT = QStringLiteral("%1%2%3");
    const QString NEWLINE = "\n";
    const QString NONE = QStringLiteral("NONE");
    const int POLYNOMIAL_DEGREE = 11;
    const int ROUNDING_PRECISION = 5;
    const float ROUNDING_PRECISION_DECIMAL = 0.000000001;
    const QChar SEPARATOR = ';';
    const double STDEV_MULTIPLIER = 3.0;
    const QString TAB = "\t";

    const QString BRUKER_FILE_EXTENSION = QStringLiteral("d");
    const QString CACHED_FILE_EXTENSION = QStringLiteral("cached");
    const QString CSV_FILE_EXTENSION = QStringLiteral("csv");
    const QString FASTA_FILE_EXTENSION = QStringLiteral("fasta");
    const QString HDF_FILE_EXTENSION = QStringLiteral("hdf");
    const QString MZML_FILE_EXTENSION = QStringLiteral("mzml");
    const QString THERMO_RAW_FILE_EXTENSION = QStringLiteral("raw");
    const QString PRQ_FILE_EXTENSION = QStringLiteral("prqFF");
    const QString PSM_FILE_EXTENSION = QStringLiteral("psm");
    const QString PSM_SCORED_FILE_EXTENSION = QStringLiteral("scored");
    const QString CONFIG_FILE_EXTENSION = QStringLiteral("radiantConfig");
    const QString LEGACY_CONFIG_FILE_EXTENSION = QStringLiteral("pythiaConfig");
    // const QString PYTHIA_CAL_FILE_EXTENSION = QStringLiteral("pythiaCAL");
    const QString RADIANT_DIA_FILE_EXTENSION = QStringLiteral("radiantDIA");
    const QString TOML_FILE_EXTENSION = QStringLiteral("toml");

    const QString DOT_CACHED_FILE_EXTENSION = QStringLiteral(".cached");
    const QString DOT_CSV_FILE_EXTENSION = QStringLiteral(".csv");
    const QString DOT_FASTA_FILE_EXTENSION = QStringLiteral(".fasta");
    const QString DOT_HDF_FILE_EXTENSION = QStringLiteral(".hdf");
    const QString DOT_MZML_FILE_EXTENSION = QStringLiteral(".mzml");
    const QString DOT_PRQ_FILE_EXTENSION = QStringLiteral(".prq");
    const QString DOT_PSM_FILE_EXTENSION = QStringLiteral(".psm");
    const QString DOT_PSM_SCORED_FILE_EXTENSION = QStringLiteral(".scored");
    // const QString DOT_PYTHIA_FILE_EXTENSION = QStringLiteral(".pythia");
    // const QString DOT_PYTHIA_CAL_FILE_EXTENSION = QStringLiteral(".pythiaCAL");
    const QString DOT_RADIANT_DIA_FILE_EXTENSION = QStringLiteral(".radiantDIA");
    const QString DOT_TOML_FILE_EXTENSION = QStringLiteral(".toml");

    const QString Y_IONS = QStringLiteral("yIons");
    const QString B_IONS = QStringLiteral("bIons");
    const QString Y2_IONS = QStringLiteral("y2Ions");
    const QString B2_IONS = QStringLiteral("b2Ions");
    const QString A_IONS = QStringLiteral("aIons");
    const QString Y_NH3_IONS = QStringLiteral("yNH3");
    const QString Y_H2O_IONS = QStringLiteral("yH20");
    const QString B_NH3_IONS= QStringLiteral("bNH3");
    const QString B_H2O_IONS = QStringLiteral("bH20");
    const QString PRECURSOR_IONS = QStringLiteral("precursorIons");

    const float TIGHT_1_FRACTION = 0.45;
    const float TIGHT_2_FRACTION = 0.20;

    const int NUMBER_OF_THE_BEAST = 666;

    const int MIN_MS2_IONS = 6;

    const QString MS1Key = QStringLiteral("-1000");

    static QString VERSION();
};

class GlobalTimer {

public:
    GlobalTimer() {
        m_timer.start();
    }

    [[nodiscard]] QString elapsed() const {
        const int minutesElapsed = static_cast<int>(std::floor(m_timer.elapsed() / (1000 * 60.0)));
        const int secondsElapsed = static_cast<int>(std::floor(m_timer.elapsed() / 1000.0) - (minutesElapsed * 60.0));
        const QString timerGoneBy = secondsElapsed < 10 ? QStringLiteral("[%1:0%2 Peak:Current RSS %3:%4 mB]") : QStringLiteral("[%1:%2 Peak:Current RSS %3:%4 mB]");
        return timerGoneBy.arg(minutesElapsed).arg(secondsElapsed).arg(ParallelUtils::getPeakRSS()).arg(ParallelUtils::getCurrentRSS());
    }

    QElapsedTimer* timer() {
        return &m_timer;
    }

private:
    QElapsedTimer m_timer;

};


const extern UTILSLIB_EXPORTS GlobalSettings S_GLOBAL_SETTINGS;

const extern UTILSLIB_EXPORTS GlobalTimer S_GLOBAL_TIMER;


#endif //GLOBALSETTINGS_H
