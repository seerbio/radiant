//
// Created by anichols on 2/20/24.
//

#include <arrow/api.h>
#include <arrow/filesystem/localfs.h>
#include <arrow/io/api.h>
#include <parquet/arrow/reader.h>

#include "FragLibTsvReader.h"

#include "AminoAcids.h"
#include "ChemConstants.h"
#include "FragLibReader.h"
#include "FragLibReaderRow.h"
#include "ParallelUtils.h"
#include "PeptideStringWithMods.h"

#include <nanoflann.hpp>
#include <Eigen/Dense>

#include <QtConcurrent/QtConcurrent>
#include <QDebug>
#include <QElapsedTimer>
#include <QFile>
#include <QFileInfo>
#include <QSet>

#include <algorithm>
#include <array>
#include <atomic>
#include <charconv>
#include <cstring>
#include <fstream>
#include <limits>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

#ifdef __linux__
#include <sys/mman.h>
#include <unistd.h>
#endif


namespace {
    using namespace FragLibTsvReaderRowNamespace;

    const QMap<QChar, double> &sourceResidueToDeltaMassMap() {
        static const QMap<QChar, double> map = AminoAcids::diannMutateAminoAcidToMass();
        return map;
    }

    const QMap<QChar, QVector<QChar>> &sourceResiduesByMutatedResidueMap() {
        static const QMap<QChar, QVector<QChar>> map = []() {
            QMap<QChar, QVector<QChar>> sourceResiduesByMutatedResidue;
            const QMap<QChar, QChar> sourceToMutated = AminoAcids::diannMutateAminoAcidToResidue();
            for (auto it = sourceToMutated.constBegin(); it != sourceToMutated.constEnd(); ++it) {
                QVector<QChar> &sourceResidues = sourceResiduesByMutatedResidue[it.value()];
                if (!sourceResidues.contains(it.key())) {
                    sourceResidues.push_back(it.key());
                }
            }
            return sourceResiduesByMutatedResidue;
        }();
        return map;
    }

    QVector<QChar> possibleSourceResiduesForMutatedResidue(const QChar mutatedResidue) {

        QVector<QChar> sourceResidues = sourceResiduesByMutatedResidueMap().value(mutatedResidue);

        if (sourceResidues.isEmpty()) {
            sourceResidues.push_back(mutatedResidue);
        }

        return sourceResidues;
    }

    PeptideStringWithMods replaceResidueAtPosition(
            const PeptideStringWithMods &peptideStringWithMods,
            int residueIndexToReplace,
            QChar replacementResidue
            ) {

        QString replaced;
        replaced.reserve(peptideStringWithMods.size());

        bool uniModOn = false;
        int residueIndex = 0;
        for (const QChar &c : peptideStringWithMods) {
            if (c == '[' || c == '(') {
                uniModOn = true;
                replaced += c;
                continue;
            }
            if (c == ']' || c == ')') {
                uniModOn = false;
                replaced += c;
                continue;
            }
            if (uniModOn) {
                replaced += c;
                continue;
            }

            replaced += (residueIndex == residueIndexToReplace) ? replacementResidue : c;
            residueIndex++;
        }

        return PeptideStringWithMods(replaced);
    }

    void maybeShiftSeriesForDecoyAnnotation(
            const bool isDecoy,
            const bool enableTerminalByPenultimateDecoyAnnotationShift,
            const bool isYSeries,
            const int ionCharge,
            const int firstIndexToMutate,
            const int secondIndexToMutate,
            const double nTermDeltaMass,
            const double cTermDeltaMass,
            QVector<double> *seriesMzVals
            ) {

        if (!isDecoy || !enableTerminalByPenultimateDecoyAnnotationShift) {
            return;
        }

        const double chargeScale = ionCharge > 1 ? (1.0 / static_cast<double>(ionCharge)) : 1.0;
        for (int i = 0; i < seriesMzVals->size(); ++i) {
            const int ionIndex = i + 1;
            const int residueIndexCoveredByFragment = ionIndex; // terminal-by-penultimate mode

            double mzShift = 0.0;
            if (isYSeries) {
                if (residueIndexCoveredByFragment >= firstIndexToMutate) {
                    mzShift += cTermDeltaMass * chargeScale;
                }
                if (residueIndexCoveredByFragment >= secondIndexToMutate) {
                    mzShift += nTermDeltaMass * chargeScale;
                }
            }
            else {
                if (residueIndexCoveredByFragment >= firstIndexToMutate) {
                    mzShift += nTermDeltaMass * chargeScale;
                }
                if (residueIndexCoveredByFragment >= secondIndexToMutate) {
                    mzShift += cTermDeltaMass * chargeScale;
                }
            }

            (*seriesMzVals)[i] += mzShift;
        }
    }

    QVector<QString> splitOnTab(
            const std::string &line,
            int expectedSize
            ) {

        QVector<QString> result;
        result.reserve(expectedSize);

        QString lineQ = QString::fromStdString(line);
        lineQ = lineQ.replace("\r", "").replace("\r\n", "");

        QStringList fields = lineQ.split('\t');

        for(const QString &field : fields) {
            result.push_back(field);
        }

        return result;
    }

    QVector<FragLibTsvColumnBinding> buildHeaderColumns(const QVector<QString> &headerLine) {
        using namespace FragLibTsvReaderRowNamespace;

        QVector<FragLibTsvColumnBinding> headerColumns;
        headerColumns.reserve(columnAliases().size());

        QHash<QString, int> headerNameToIndex;
        headerNameToIndex.reserve(headerLine.size());
        for (int headerIndex = 0; headerIndex < headerLine.size(); ++headerIndex) {
            const QString &headerName = headerLine.at(headerIndex);
            if (!headerNameToIndex.contains(headerName)) {
                headerNameToIndex.insert(headerName, headerIndex);
            }
        }

        for (const FragLibTsvColumnAliasPriority &aliasPriority : columnAliases()) {
            for (const QString &alias : aliasPriority.aliases) {
                const auto headerIndexIt = headerNameToIndex.constFind(alias);
                if (headerIndexIt == headerNameToIndex.constEnd()) {
                    continue;
                }

                headerColumns.push_back({headerIndexIt.value(), aliasPriority.column});
                break;
            }
        }

        return headerColumns;
    }

    QString normalizeLibraryModifiedPeptide(const QString &modifiedPeptide) {
        if (modifiedPeptide.size() >= 2
            && modifiedPeptide.startsWith('_')
            && modifiedPeptide.endsWith('_')) {
            return modifiedPeptide.mid(1, modifiedPeptide.size() - 2);
        }

        return modifiedPeptide;
    }

    bool hasHeaderColumn(
            const QVector<FragLibTsvColumnBinding> &headerColumns,
            const FragLibTsvColumn column
            ) {
        using namespace FragLibTsvReaderRowNamespace;

        for (const FragLibTsvColumnBinding &headerColumn : headerColumns) {
            if (headerColumn.column == column) {
                return true;
            }
        }

        return false;
    }

    Err splitPeptideSequenceChargeKey(
            const FragLibReaderRow &fragLibReaderRow,
            PeptideStringWithMods *peptideStringWithMods,
            int *charge
    ) {

        ERR_INIT

        PeptideSequenceChargeKey peptideSequenceChargeKey = fragLibReaderRow.peptideSequenceChargeKey;

        const QStringList peptideSequenceChargeKeySplit = peptideSequenceChargeKey.split(
                S_GLOBAL_SETTINGS.MODIFICATION_INTERNAL_SEP,
                Qt::SkipEmptyParts
        );

        e = ErrorUtils::isEqual(peptideSequenceChargeKeySplit.size(), 2); ree;
        e = ErrorUtils::toInt(peptideSequenceChargeKeySplit.back(), charge); ree;
        *peptideStringWithMods = PeptideStringWithMods(peptideSequenceChargeKeySplit.front());

        ERR_RETURN
    }

    using KDTree = nanoflann::KDTreeEigenMatrixAdaptor<Eigen::MatrixXd>;

    Err loadKDTreeStructuresForDeltas(
        const PeptideStringWithMods &peptideStringWithMods,
        bool isDecoy,
        bool enableTerminalByPenultimateDecoyAnnotationShift,
        int charge,
        int firstIndexToMutate,
        int secondIndexToMutate,
        double nTermDeltaMass,
        double cTermDeltaMass,
        QVector<double> *mzValsTree,
        QStringList *ionLabelsList,
        Eigen::MatrixX<double> *mat
        ) {

        ERR_INIT

        e = ErrorUtils::isNotEmpty(peptideStringWithMods); ree;

        mzValsTree->clear();
        ionLabelsList->clear();

        AminoAcids aminoAcids;

        QVector<double> bSeriesMz = peptideStringWithMods.bSeries(1, aminoAcids);
        maybeShiftSeriesForDecoyAnnotation(
                isDecoy,
                enableTerminalByPenultimateDecoyAnnotationShift,
                false,
                1,
                firstIndexToMutate,
                secondIndexToMutate,
                nTermDeltaMass,
                cTermDeltaMass,
                &bSeriesMz
                );
        mzValsTree->append(bSeriesMz);
        ionLabelsList->append(peptideStringWithMods.bSeriesIonLabels({}));

        QVector<double> ySeriesMz = peptideStringWithMods.ySeries(1, aminoAcids);
        maybeShiftSeriesForDecoyAnnotation(
                isDecoy,
                enableTerminalByPenultimateDecoyAnnotationShift,
                true,
                1,
                firstIndexToMutate,
                secondIndexToMutate,
                nTermDeltaMass,
                cTermDeltaMass,
                &ySeriesMz
                );
        mzValsTree->append(ySeriesMz);
        ionLabelsList->append(peptideStringWithMods.ySeriesIonLabels({}));

        if (charge > 1) {

            for (int i = 1; i < charge; i++) {

                const QString chargeChar = QString::number(i+1);

                QVector<double> bSeriesMzN = peptideStringWithMods.bSeries(i + 1, aminoAcids);
                maybeShiftSeriesForDecoyAnnotation(
                        isDecoy,
                        enableTerminalByPenultimateDecoyAnnotationShift,
                        false,
                        i + 1,
                        firstIndexToMutate,
                        secondIndexToMutate,
                        nTermDeltaMass,
                        cTermDeltaMass,
                        &bSeriesMzN
                        );
                mzValsTree->append(bSeriesMzN);
                ionLabelsList->append(peptideStringWithMods.bSeriesIonLabels("^" + chargeChar));

                QVector<double> ySeriesMzN = peptideStringWithMods.ySeries(i + 1, aminoAcids);
                maybeShiftSeriesForDecoyAnnotation(
                        isDecoy,
                        enableTerminalByPenultimateDecoyAnnotationShift,
                        true,
                        i + 1,
                        firstIndexToMutate,
                        secondIndexToMutate,
                        nTermDeltaMass,
                        cTermDeltaMass,
                        &ySeriesMzN
                        );
                mzValsTree->append(ySeriesMzN);
                ionLabelsList->append(peptideStringWithMods.ySeriesIonLabels("^" + chargeChar));
            }
        }

        e = ErrorUtils::isEqual(mzValsTree->size(), ionLabelsList->size());

        mat->resize(mzValsTree->size() ,2);
        mat->setZero();
        for (int i = 0; i < mzValsTree->size(); i++) {
            mat->coeffRef(i, 0) = mzValsTree->at(i);
            mat->coeffRef(i, 1) = 0.0;
        }

        ERR_RETURN
    }

    Err loadKDTreeStructures(
            const PeptideStringWithMods &peptideStringWithMods,
            bool isDecoy,
            bool enableTerminalByPenultimateDecoyAnnotationShift,
            int charge,
            QVector<double> *mzValsTree,
            QStringList *ionLabelsList,
            Eigen::MatrixX<double> *mat
            ) {

        ERR_INIT

        e = ErrorUtils::isNotEmpty(peptideStringWithMods); ree;

        constexpr int firstIndexToMutate = 1;
        int secondIndexToMutate = std::numeric_limits<int>::max();
        double nTermDeltaMass = 0.0;
        double cTermDeltaMass = 0.0;

        const PeptideString peptideString = peptideStringWithMods.removeUniModChars();
        if (peptideString.size() >= 3) {
            secondIndexToMutate = peptideString.size() - 2;
            const QMap<QChar, double> diannMutateAminoAcidToMass = AminoAcids::diannMutateAminoAcidToMass();
            nTermDeltaMass = diannMutateAminoAcidToMass.value(peptideString.at(firstIndexToMutate));
            cTermDeltaMass = diannMutateAminoAcidToMass.value(peptideString.at(secondIndexToMutate));
        }

        e = loadKDTreeStructuresForDeltas(
                peptideStringWithMods,
                isDecoy,
                enableTerminalByPenultimateDecoyAnnotationShift,
                charge,
                firstIndexToMutate,
                secondIndexToMutate,
                nTermDeltaMass,
                cTermDeltaMass,
                mzValsTree,
                ionLabelsList,
                mat
                ); ree;

        ERR_RETURN
    }

    bool matchMzValsToIonTypeAgainstKDTree(
            const QVector<float> &mzValsToPair,
            const QVector<double> &mzValsTree,
            const QStringList &ionLabelsList,
            const Eigen::MatrixX<double> &mat,
            const PeptideStringWithMods &peptideStringWithModsForDebug,
            bool isDecoyForDebug,
            QString *ionLabels,
            double *totalResidualError,
            bool printDebugOnFailure
        ) {

        if (mzValsToPair.isEmpty() || mzValsTree.isEmpty() || ionLabelsList.isEmpty()) {
            return false;
        }

        const int treeLeafSize = 5;
        KDTree kdTree(static_cast<int>(mat.cols()), mat, treeLeafSize);

        double totalResidual = 0.0;
        QStringList ionLabelsFoundList;
        for (float mzVal : mzValsToPair) {

            if (mzVal < 1) {
                continue;
            }

            const size_t numResults = 1;
            std::vector<double> queryPt = {mzVal, 0.0};
            std::vector<long> mzIndex(numResults);
            std::vector<double> outDistSqr(numResults);

            const size_t resultsSize = kdTree.index->knnSearch(
                    queryPt.data(),
                    numResults,
                    mzIndex.data(),
                    outDistSqr.data()
            );
            if (!(resultsSize > 0)) {
                return false;
            }

            const double mzValClosestFound = mzValsTree.at(static_cast<int>(mzIndex.front()));
            const double distanceFromFound = std::abs(mzValClosestFound - mzVal);

            if (distanceFromFound > 0.2) {
                if (printDebugOnFailure) {
                    qDebug() << peptideStringWithModsForDebug;
                    qDebug() << "Decoy:" << isDecoyForDebug;
                    qDebug() << "Searched mzVal:" << mzVal;
                    qDebug() << "Closest val found:" << mzValClosestFound;
                    qDebug() << "Distance from closest val found:" << distanceFromFound;
                    qDebug() << "Theo Frag" << mzValsTree;
                    qDebug() << "Emp Frag" << mzValsToPair;
                }
                return false;
            }

            totalResidual += distanceFromFound;
            ionLabelsFoundList.push_back(ionLabelsList.value(static_cast<int>(mzIndex.front())));
        }

        if (totalResidualError) {
            *totalResidualError = totalResidual;
        }
        *ionLabels = ionLabelsFoundList.join(S_GLOBAL_SETTINGS.SEPARATOR);
        return true;
    }

    Err matchMzValsToIonType(
            const QVector<float> &mzValsToPair,
            const PeptideStringWithMods &peptideStringWithMods,
            bool isDecoy,
            int charge,
            bool enableTerminalByPenultimateDecoyAnnotationShift,
            QString *ionLabels
            ) {

        ERR_INIT

        e = ErrorUtils::isNotEmpty(mzValsToPair); ree;
        e = ErrorUtils::isNotEmpty(peptideStringWithMods); ree;

        const bool shouldEnumeratePreimages
                = isDecoy && enableTerminalByPenultimateDecoyAnnotationShift && peptideStringWithMods.sizeNoMods() >= 3;

        if (shouldEnumeratePreimages) {
            const PeptideString peptideString = peptideStringWithMods.removeUniModChars();
            constexpr int firstIndexToMutate = 1;
            const int secondIndexToMutate = peptideString.size() - 2;

            const QVector<QChar> nTermSourceResidueCandidates
                    = possibleSourceResiduesForMutatedResidue(peptideString.at(firstIndexToMutate));
            const QVector<QChar> cTermSourceResidueCandidates
                    = possibleSourceResiduesForMutatedResidue(peptideString.at(secondIndexToMutate));
            const QMap<QChar, double> &sourceResidueToDeltaMass = sourceResidueToDeltaMassMap();
            constexpr double earlyExitResidualEpsilon = 1e-3;

            bool foundAnyMatch = false;
            double bestResidual = std::numeric_limits<double>::max();
            QString bestIonLabels;

            QVector<double> firstCandidateMzValsTree;
            QStringList firstCandidateIonLabelsList;
            Eigen::MatrixX<double> firstCandidateMat;
            bool firstCandidateBuilt = false;
            bool shouldStopSearch = false;

            for (const QChar cTermSourceResidue : cTermSourceResidueCandidates) {
                const PeptideStringWithMods sourcePeptideStringWithModsCterm = replaceResidueAtPosition(
                        peptideStringWithMods,
                        secondIndexToMutate,
                        cTermSourceResidue
                        );

                for (const QChar nTermSourceResidue : nTermSourceResidueCandidates) {
                    const PeptideStringWithMods sourcePeptideStringWithMods = replaceResidueAtPosition(
                            sourcePeptideStringWithModsCterm,
                            firstIndexToMutate,
                            nTermSourceResidue
                            );

                    const double nTermDeltaMass = sourceResidueToDeltaMass.value(nTermSourceResidue);
                    const double cTermDeltaMass = sourceResidueToDeltaMass.value(cTermSourceResidue);
                    QVector<double> mzValsTree;
                    QStringList ionLabelsList;
                    Eigen::MatrixX<double> mat;
                    e = loadKDTreeStructuresForDeltas(
                            sourcePeptideStringWithMods,
                            isDecoy,
                            enableTerminalByPenultimateDecoyAnnotationShift,
                            charge,
                            firstIndexToMutate,
                            secondIndexToMutate,
                            nTermDeltaMass,
                            cTermDeltaMass,
                            &mzValsTree,
                            &ionLabelsList,
                            &mat
                            ); ree;

                    if (!firstCandidateBuilt) {
                        firstCandidateMzValsTree = mzValsTree;
                        firstCandidateIonLabelsList = ionLabelsList;
                        firstCandidateMat = mat;
                        firstCandidateBuilt = true;
                    }

                    QString ionLabelsCandidate;
                    double residual = 0.0;
                    const bool candidateMatched = matchMzValsToIonTypeAgainstKDTree(
                            mzValsToPair,
                            mzValsTree,
                            ionLabelsList,
                            mat,
                            peptideStringWithMods,
                            isDecoy,
                            &ionLabelsCandidate,
                            &residual,
                            false
                            );
                    if (!candidateMatched) {
                        continue;
                    }

                    if (!foundAnyMatch || residual < bestResidual) {
                        foundAnyMatch = true;
                        bestResidual = residual;
                        bestIonLabels = ionLabelsCandidate;

                        if (bestResidual <= earlyExitResidualEpsilon) {
                            shouldStopSearch = true;
                            break;
                        }
                    }
                }

                if (shouldStopSearch) {
                    break;
                }
            }

            if (!foundAnyMatch) {
                if (firstCandidateBuilt) {
                    QString ignoredIonLabels;
                    double ignoredResidual = 0.0;
                    const bool ignoredMatch = matchMzValsToIonTypeAgainstKDTree(
                            mzValsToPair,
                            firstCandidateMzValsTree,
                            firstCandidateIonLabelsList,
                            firstCandidateMat,
                            peptideStringWithMods,
                            isDecoy,
                            &ignoredIonLabels,
                            &ignoredResidual,
                            true
                            );
                    Q_UNUSED(ignoredMatch)
                }
                rrr(eValueError);
            }

            *ionLabels = bestIonLabels;
            ERR_RETURN
        }

        QVector<double> mzValsTree;
        QStringList ionLabelsList;
        Eigen::MatrixX<double> mat;
        e = loadKDTreeStructures(
                peptideStringWithMods,
                isDecoy,
                enableTerminalByPenultimateDecoyAnnotationShift,
                charge,
                &mzValsTree,
                &ionLabelsList,
                &mat
                ); ree;

        double ignoredResidual = 0.0;
        const bool matched = matchMzValsToIonTypeAgainstKDTree(
                mzValsToPair,
                mzValsTree,
                ionLabelsList,
                mat,
                peptideStringWithMods,
                isDecoy,
                ionLabels,
                &ignoredResidual,
                true
                );
        e = ErrorUtils::isTrue(matched); ree;

        ERR_RETURN
    }

    Err buildIonLabels(
            const FragLibReaderRow &fragLibReaderRow,
            bool enableTerminalByPenultimateDecoyAnnotationShift,
            QString *ionLabels
    ) {

        ERR_INIT

        PeptideStringWithMods peptideStringWithMods;
        int charge;
        e = splitPeptideSequenceChargeKey(
                fragLibReaderRow,
                &peptideStringWithMods,
                &charge
        ); ree;

        e = matchMzValsToIonType(
                fragLibReaderRow.mzVals,
                peptideStringWithMods,
                fragLibReaderRow.isDecoy,
                charge,
                enableTerminalByPenultimateDecoyAnnotationShift,
                ionLabels
        ); ree;

        ERR_RETURN
    }

    void parallelLogic(
            FragLibReaderRow &fragLibReaderRow,
            bool enableTerminalByPenultimateDecoyAnnotationShift
            ) {

        ERR_INIT

        e = buildIonLabels(
                fragLibReaderRow,
                enableTerminalByPenultimateDecoyAnnotationShift,
                &fragLibReaderRow.ionLabels
                );

        if (e != eNoError) {
            throw std::runtime_error("Building Ion Labels didn't work out"); einfo;
        }

    }

    template <typename Container>
    Err addIonLabelInformation(
            Container *fragLibReaderRows,
            bool enableTerminalByPenultimateDecoyAnnotationShift
            ) {

        ERR_INIT

#define PARALLEL_LABELS
#ifdef PARALLEL_LABELS
    const auto buildLabelsLogic = [enableTerminalByPenultimateDecoyAnnotationShift](FragLibReaderRow &fragLibReaderRow) {
        parallelLogic(fragLibReaderRow, enableTerminalByPenultimateDecoyAnnotationShift);
    };
    QFuture<void> futures = QtConcurrent::map(*fragLibReaderRows, buildLabelsLogic);
    futures.waitForFinished();
#else
        for (FragLibReaderRow &flrr : *fragLibReaderRows) {
            parallelLogic(flrr, enableTerminalByPenultimateDecoyAnnotationShift);
        }
#endif

        ERR_RETURN
    }

    Err normalizeIntensityValues(
        const QVector<float> &intensityVals,
        QVector<float> *intensityValsNormalized
        ) {

        ERR_INIT

        e = ErrorUtils::isNotEmpty(intensityVals); ree;
        intensityValsNormalized->clear();

        const float intensityMax = *std::max_element(intensityVals.begin(), intensityVals.end());
        std::transform(
            intensityVals.begin(),
            intensityVals.end(),
            std::back_inserter(*intensityValsNormalized),
            [intensityMax](const float val) {return val / std::max(1.0f, intensityMax); }
            );

        ERR_RETURN
    }

    inline std::string_view trimAscii(std::string_view sv) {
        while (!sv.empty() && (sv.front() == ' ' || sv.front() == '\t' || sv.front() == '\r')) {
            sv.remove_prefix(1);
        }
        while (!sv.empty() && (sv.back() == ' ' || sv.back() == '\t' || sv.back() == '\r')) {
            sv.remove_suffix(1);
        }
        return sv;
    }

    inline double parseDoubleFast(std::string_view sv, double defaultVal) {
        sv = trimAscii(sv);
        if (sv.empty()) {
            return defaultVal;
        }
        double val = defaultVal;
        const char *begin = sv.data();
        const char *end = begin + sv.size();
        const auto res = std::from_chars(begin, end, val);
        if (res.ec == std::errc{} && res.ptr == end) {
            return val;
        }
        bool ok = false;
        const double qv = QString::fromUtf8(begin, static_cast<int>(sv.size())).toDouble(&ok);
        return ok ? qv : defaultVal;
    }

    inline int parseIntFast(std::string_view sv, int defaultVal) {
        sv = trimAscii(sv);
        if (sv.empty()) {
            return defaultVal;
        }
        int val = defaultVal;
        const char *begin = sv.data();
        const char *end = begin + sv.size();
        const auto res = std::from_chars(begin, end, val);
        if (res.ec == std::errc{} && res.ptr == end) {
            return val;
        }
        bool ok = false;
        const int qv = QString::fromUtf8(begin, static_cast<int>(sv.size())).toInt(&ok);
        return ok ? qv : defaultVal;
    }

    inline int parseDecoyFast(std::string_view sv) {
        if (sv.size() == 1) {
            return sv[0] == '1' ? 1 : 0;
        }
        if (sv.size() == 4
            && (sv[0] == 't' || sv[0] == 'T')
            && (sv[1] == 'r' || sv[1] == 'R')
            && (sv[2] == 'u' || sv[2] == 'U')
            && (sv[3] == 'e' || sv[3] == 'E')) {
            return 1;
        }
        return 0;
    }

    inline std::string_view normalizeModPepSv(std::string_view sv) {
        if (sv.size() >= 2 && sv.front() == '_' && sv.back() == '_') {
            sv.remove_prefix(1);
            sv.remove_suffix(1);
        }
        return sv;
    }

    inline bool isValidModifiedPeptideAscii(std::string_view modPep) {
        if (modPep.empty()) {
            return false;
        }
        static const std::array<bool, 128> allowed = []() {
            std::array<bool, 128> tbl{};
            const QList<QChar> residues = AminoAcids::aminoAcids().keys();
            for (const QChar &qc : residues) {
                const ushort u = qc.unicode();
                if (u < 128) {
                    tbl[u] = true;
                }
            }
            return tbl;
        }();

        bool inMod = false;
        for (const char ch : modPep) {
            const unsigned char uch = static_cast<unsigned char>(ch);
            if (uch >= 128) {
                return false;
            }
            if (ch == '[' || ch == '(') {
                inMod = true;
                continue;
            }
            if (ch == ']' || ch == ')') {
                inMod = false;
                continue;
            }
            if (!inMod && !allowed[uch]) {
                return false;
            }
        }
        return true;
    }

    struct PrecursorAccum {
        bool hasData = false;
        std::string modPep;
        int precursorCharge = -1;
        int decoy = -1;
        float iRT = 1.0f;
        float iM = -1.0f;
        float precursorMz = -1.0f;
        std::string proteinGroups;
        QVector<float> mzVals;
        QVector<float> intensityVals;
        std::string labelsBuf;

        void reset(std::string_view mp, int ch) {
            hasData = true;
            modPep.assign(mp.data(), mp.size());
            precursorCharge = ch;
            decoy = -1;
            iRT = 1.0f;
            iM = -1.0f;
            precursorMz = -1.0f;
            proteinGroups.clear();
            mzVals.clear();
            intensityVals.clear();
            labelsBuf.clear();
        }

        void mergeFrom(const PrecursorAccum &other) {
            if (!other.hasData) {
                return;
            }
            if (!hasData) {
                *this = other;
                return;
            }
            if (!other.mzVals.isEmpty()) {
                const int oldSize = mzVals.size();
                mzVals.resize(oldSize + other.mzVals.size());
                std::copy(other.mzVals.begin(), other.mzVals.end(), mzVals.begin() + oldSize);
            }
            if (!other.intensityVals.isEmpty()) {
                const int oldSize = intensityVals.size();
                intensityVals.resize(oldSize + other.intensityVals.size());
                std::copy(other.intensityVals.begin(), other.intensityVals.end(), intensityVals.begin() + oldSize);
            }
            if (!other.labelsBuf.empty()) {
                if (!labelsBuf.empty()) {
                    labelsBuf.push_back(';');
                }
                labelsBuf.append(other.labelsBuf);
            }
            iRT = other.iRT;
            iM = other.iM;
            precursorMz = other.precursorMz;
            decoy = other.decoy;
            proteinGroups = other.proteinGroups;
        }

        bool finalize(FragLibReaderRow *outRow) {
            if (mzVals.isEmpty()) {
                return false;
            }
            const float intensityMax = *std::max_element(intensityVals.begin(), intensityVals.end());
            const float invMax = 1.0f / std::max(1.0f, intensityMax);
            for (float &v : intensityVals) {
                v *= invMax;
            }

            outRow->precursorCharge = precursorCharge;
            outRow->iRT = iRT;
            outRow->iM = iM;
            outRow->intensityVals = std::move(intensityVals);
            outRow->mzVals = std::move(mzVals);
            outRow->ionLabels = QString::fromUtf8(labelsBuf.data(), static_cast<int>(labelsBuf.size()));
            outRow->isDecoy = decoy;
            outRow->peptideSequenceChargeKey =
                QString::fromUtf8(modPep.data(), static_cast<int>(modPep.size()))
                + QLatin1Char('|')
                + QString::number(precursorCharge);
            outRow->proteinGroups = QString::fromUtf8(proteinGroups.data(), static_cast<int>(proteinGroups.size()));
            outRow->mass = (precursorMz * static_cast<float>(precursorCharge))
                           - (ChemConstants::PROTON * precursorCharge);
            outRow->sequenceValidated = (precursorCharge >= 0 && isValidModifiedPeptideAscii(modPep)) ? 1 : -1;

            hasData = false;
            return true;
        }
    };

    struct TsvChunkResult {
        bool hasFirst = false;
        bool singlePrecursor = false;
        PrecursorAccum first;
        QVector<FragLibReaderRow> completeRows;
        bool hasLast = false;
        PrecursorAccum last;
        int droppedFragmentChargeCount = 0;
        QSet<QString> precursorsWithDroppedFragmentCharge;
    };

    void parseTsvRange(
            const char *chunkStart,
            const char *chunkEnd,
            const std::vector<int8_t> &colIdxToEnum,
            int maxBoundCol,
            bool hasDecoyColumn,
            bool isFirstChunk,
            TsvChunkResult *out
            ) {
        using namespace FragLibTsvReaderRowNamespace;

        PrecursorAccum cur;
        bool startedFirst = false;
        bool movedFirstToComplete = false;
        char numBuf[32];

        const char *p = chunkStart;
        while (p < chunkEnd) {
            const char *nl = static_cast<const char *>(std::memchr(p, '\n', static_cast<size_t>(chunkEnd - p)));
            const char *lineEnd = nl ? nl : chunkEnd;
            const char *nextP = nl ? (nl + 1) : chunkEnd;

            if (lineEnd > p && *(lineEnd - 1) == '\r') {
                --lineEnd;
            }
            if (lineEnd == p) {
                p = nextP;
                continue;
            }

            std::string_view precursorMzSv;
            std::string_view productMzSv;
            std::string_view trSv;
            std::string_view imSv;
            std::string_view intSv;
            std::string_view decoySv;
            std::string_view modPepSv;
            std::string_view precChSv;
            std::string_view fragTypeSv;
            std::string_view fragChSv;
            std::string_view fragSerSv;
            std::string_view protGrpSv;

            const char *fStart = p;
            int colIdx = 0;
            while (colIdx <= maxBoundCol) {
                const char *tab = static_cast<const char *>(std::memchr(fStart, '\t', static_cast<size_t>(lineEnd - fStart)));
                const char *fEnd = tab ? tab : lineEnd;
                if (colIdx < static_cast<int>(colIdxToEnum.size())) {
                    const int8_t enumVal = colIdxToEnum[static_cast<size_t>(colIdx)];
                    if (enumVal >= 0) {
                        const std::string_view sv(fStart, static_cast<size_t>(fEnd - fStart));
                        switch (static_cast<FragLibTsvColumn>(enumVal)) {
                            case FragLibTsvColumn::PrecursorMz: precursorMzSv = sv; break;
                            case FragLibTsvColumn::ProductMz: productMzSv = sv; break;
                            case FragLibTsvColumn::TrRecalibrated: trSv = sv; break;
                            case FragLibTsvColumn::IonMobility: imSv = sv; break;
                            case FragLibTsvColumn::LibraryIntensity: intSv = sv; break;
                            case FragLibTsvColumn::Decoy: decoySv = sv; break;
                            case FragLibTsvColumn::ModifiedPeptide: modPepSv = sv; break;
                            case FragLibTsvColumn::PrecursorCharge: precChSv = sv; break;
                            case FragLibTsvColumn::FragmentType: fragTypeSv = sv; break;
                            case FragLibTsvColumn::FragmentCharge: fragChSv = sv; break;
                            case FragLibTsvColumn::FragmentSeriesNumber: fragSerSv = sv; break;
                            case FragLibTsvColumn::ProteinGroup: protGrpSv = sv; break;
                        }
                    }
                }
                ++colIdx;
                if (!tab) {
                    break;
                }
                fStart = tab + 1;
            }

            modPepSv = normalizeModPepSv(modPepSv);
            const int precursorCharge = parseIntFast(precChSv, -1);
            const double productMz = parseDoubleFast(productMzSv, -1.0);
            const int fragmentCharge = parseIntFast(fragChSv, -1);

            if (productMz > 0.0 && fragmentCharge > precursorCharge) {
                out->droppedFragmentChargeCount++;
                out->precursorsWithDroppedFragmentCharge.insert(
                    QString::fromUtf8(modPepSv.data(), static_cast<int>(modPepSv.size()))
                    + QLatin1Char('|')
                    + QString::number(precursorCharge)
                );
                p = nextP;
                continue;
            }

            if (!cur.hasData) {
                cur.reset(modPepSv, precursorCharge);
                startedFirst = true;
            } else if (cur.precursorCharge != precursorCharge || cur.modPep != modPepSv) {
                if (!isFirstChunk && !movedFirstToComplete) {
                    out->hasFirst = true;
                    out->singlePrecursor = false;
                    out->first = std::move(cur);
                    movedFirstToComplete = true;
                } else {
                    FragLibReaderRow row;
                    if (cur.finalize(&row)) {
                        out->completeRows.push_back(std::move(row));
                    }
                }
                cur.reset(modPepSv, precursorCharge);
            }

            if (productMz < 1.0) {
                p = nextP;
                continue;
            }

            const double precursorMz = parseDoubleFast(precursorMzSv, -1.0);
            const double trRecal = parseDoubleFast(trSv, -1.0);
            const double ionMob = parseDoubleFast(imSv, -1.0);
            const double libInt = parseDoubleFast(intSv, -1.0);
            const int decoy = !hasDecoyColumn ? 0 : (decoySv.empty() ? -1 : parseDecoyFast(decoySv));
            const int fragSerNum = parseIntFast(fragSerSv, -1);

            if (fragmentCharge > 0) {
                if (!cur.labelsBuf.empty()) {
                    cur.labelsBuf.push_back(';');
                }
                cur.labelsBuf.append(fragTypeSv.data(), fragTypeSv.size());
                const auto serRes = std::to_chars(numBuf, numBuf + sizeof(numBuf), fragSerNum);
                cur.labelsBuf.append(numBuf, serRes.ptr);
                if (fragmentCharge != 1) {
                    cur.labelsBuf.push_back('^');
                    const auto chRes = std::to_chars(numBuf, numBuf + sizeof(numBuf), fragmentCharge);
                    cur.labelsBuf.append(numBuf, chRes.ptr);
                }
            }

            cur.mzVals.push_back(static_cast<float>(productMz));
            cur.intensityVals.push_back(static_cast<float>(libInt));
            cur.iRT = static_cast<float>(trRecal);
            cur.iM = static_cast<float>(ionMob);
            cur.precursorMz = static_cast<float>(precursorMz);
            cur.decoy = decoy;
            cur.proteinGroups.assign(protGrpSv.data(), protGrpSv.size());

            p = nextP;
        }

        if (cur.hasData) {
            if (!isFirstChunk && startedFirst && !movedFirstToComplete) {
                out->hasFirst = true;
                out->singlePrecursor = true;
                out->first = std::move(cur);
            } else {
                out->hasLast = true;
                out->last = std::move(cur);
            }
        }
    }

    template <typename Container>
    Err readTsvMapped(
            const QString &tsvFilePath,
            bool enableTerminalByPenultimateDecoyAnnotationShift,
            Container *fragLibReaderRows
            ) {
        ERR_INIT
        using namespace FragLibTsvReaderRowNamespace;

        QFile file(tsvFilePath);
        e = ErrorUtils::isTrue(file.open(QIODevice::ReadOnly), eFileError); ree;
        const qint64 fileSize = file.size();
        if (fileSize <= 0) {
            ERR_RETURN
        }

        uchar *mappedPtr = file.map(0, fileSize);
        e = ErrorUtils::isTrue(mappedPtr != nullptr, eFileError); ree;

        const char *data = reinterpret_cast<const char *>(mappedPtr);
        const char *dataEnd = data + fileSize;

#ifdef __linux__
        posix_madvise(mappedPtr, static_cast<size_t>(fileSize), POSIX_MADV_SEQUENTIAL);
#endif

        const char *headerNl = static_cast<const char *>(std::memchr(data, '\n', static_cast<size_t>(fileSize)));
        const char *headerEnd = headerNl ? headerNl : dataEnd;
        const char *bodyStart = headerNl ? (headerNl + 1) : dataEnd;
        if (headerEnd > data && *(headerEnd - 1) == '\r') {
            --headerEnd;
        }

        QVector<QString> header;
        {
            const char *p = data;
            while (p <= headerEnd) {
                const char *tab = static_cast<const char *>(std::memchr(p, '\t', static_cast<size_t>(headerEnd - p)));
                const char *fEnd = tab ? tab : headerEnd;
                header.push_back(QString::fromUtf8(p, static_cast<int>(fEnd - p)));
                if (!tab) {
                    break;
                }
                p = tab + 1;
            }
        }

        const QVector<FragLibTsvColumnBinding> headerColumns = buildHeaderColumns(header);
        e = ErrorUtils::isTrue(!headerColumns.isEmpty()); ree;
        const bool hasDecoyColumn = hasHeaderColumn(headerColumns, FragLibTsvColumn::Decoy);
        if (!hasDecoyColumn) {
            qWarning() << qPrintable(S_GLOBAL_TIMER.elapsed())
                       << "Library TSV is missing the" << DECOY
                       << "column; assuming all entries are non-decoys";
        }

        std::vector<int8_t> colIdxToEnum(static_cast<size_t>(header.size()), -1);
        int maxBoundCol = 0;
        for (const FragLibTsvColumnBinding &b : headerColumns) {
            if (b.headerIndex >= 0 && b.headerIndex < header.size()) {
                colIdxToEnum[static_cast<size_t>(b.headerIndex)] = static_cast<int8_t>(b.column);
                maxBoundCol = std::max(maxBoundCol, b.headerIndex);
            }
        }

        const qint64 bodyBytes = dataEnd - bodyStart;
        constexpr qint64 kMinParallelBytes = 4LL * 1024LL * 1024LL;
        int numChunks = 1;
        const int poolThreads = std::max(1, ParallelUtils::globalThreadPoolThreadCount());
        if (poolThreads > 1 && bodyBytes >= kMinParallelBytes) {
            const int maxBySize = static_cast<int>(bodyBytes / kMinParallelBytes);
            numChunks = std::max(1, std::min(poolThreads * 4, maxBySize));
        }

        struct Range {
            const char *start;
            const char *end;
        };
        std::vector<Range> ranges;
        ranges.reserve(static_cast<size_t>(numChunks));
        const char *curStart = bodyStart;
        for (int c = 0; c < numChunks; ++c) {
            if (curStart >= dataEnd) {
                break;
            }
            const char *curEnd = dataEnd;
            if (c + 1 < numChunks) {
                const qint64 targetOffset = (bodyBytes * (c + 1)) / numChunks;
                const char *approx = bodyStart + targetOffset;
                if (approx < curStart) {
                    approx = curStart;
                }
                if (approx < dataEnd) {
                    const char *nl = static_cast<const char *>(std::memchr(approx, '\n', static_cast<size_t>(dataEnd - approx)));
                    curEnd = nl ? (nl + 1) : dataEnd;
                }
            }
            if (curEnd > curStart) {
                ranges.push_back({curStart, curEnd});
            }
            curStart = curEnd;
        }

        std::vector<TsvChunkResult> results(ranges.size());
        if (ranges.size() <= 1) {
            if (!ranges.empty()) {
                parseTsvRange(ranges[0].start, ranges[0].end, colIdxToEnum, maxBoundCol, hasDecoyColumn, true, &results[0]);
            }
        } else {
            const int nChunks = static_cast<int>(ranges.size());
#ifdef __linux__
            const size_t pageSize = static_cast<size_t>(sysconf(_SC_PAGESIZE));
#endif
            QVector<QFuture<void>> futures;
            futures.reserve(nChunks);
            for (int c = 0; c < nChunks; ++c) {
                futures.push_back(QtConcurrent::run([&, c]() {
                    parseTsvRange(
                        ranges[static_cast<size_t>(c)].start,
                        ranges[static_cast<size_t>(c)].end,
                        colIdxToEnum,
                        maxBoundCol,
                        hasDecoyColumn,
                        c == 0,
                        &results[static_cast<size_t>(c)]
                    );
#ifdef __linux__
                    if (pageSize > 0) {
                        const uintptr_t sAddr = reinterpret_cast<uintptr_t>(ranges[static_cast<size_t>(c)].start);
                        const uintptr_t eAddr = reinterpret_cast<uintptr_t>(ranges[static_cast<size_t>(c)].end);
                        const uintptr_t alignedS = (sAddr + pageSize - 1) & ~(pageSize - 1);
                        const uintptr_t alignedE = eAddr & ~(pageSize - 1);
                        if (alignedE > alignedS) {
                            madvise(reinterpret_cast<void *>(alignedS), alignedE - alignedS, MADV_DONTNEED);
                        }
                    }
#endif
                }));
            }
            for (QFuture<void> &f : futures) {
                f.waitForFinished();
            }
        }

        file.unmap(mappedPtr);
        file.close();

        int estimatedRows = 2;
        int droppedFragmentChargeCount = 0;
        QSet<QString> precursorsWithDroppedFragmentCharge;
        for (const TsvChunkResult &r : results) {
            estimatedRows += r.completeRows.size() + 2;
            droppedFragmentChargeCount += r.droppedFragmentChargeCount;
            precursorsWithDroppedFragmentCharge.unite(r.precursorsWithDroppedFragmentCharge);
        }
        fragLibReaderRows->reserve(estimatedRows);

        PrecursorAccum active;
        for (TsvChunkResult &r : results) {
            if (r.hasFirst) {
                if (active.hasData && active.precursorCharge == r.first.precursorCharge && active.modPep == r.first.modPep) {
                    active.mergeFrom(r.first);
                } else {
                    if (active.hasData) {
                        FragLibReaderRow row;
                        if (active.finalize(&row)) {
                            fragLibReaderRows->push_back(std::move(row));
                        }
                    }
                    active = std::move(r.first);
                }
                if (!r.singlePrecursor) {
                    FragLibReaderRow row;
                    if (active.finalize(&row)) {
                        fragLibReaderRows->push_back(std::move(row));
                    }
                    active.hasData = false;
                }
            }
            for (FragLibReaderRow &row : r.completeRows) {
                fragLibReaderRows->push_back(std::move(row));
            }
            if (r.hasLast) {
                active = std::move(r.last);
            }
        }
        if (active.hasData) {
            FragLibReaderRow row;
            if (active.finalize(&row)) {
                fragLibReaderRows->push_back(std::move(row));
            }
        }

        if (!fragLibReaderRows->isEmpty()
            && (fragLibReaderRows->front().ionLabels.contains("-1^") || fragLibReaderRows->front().ionLabels.isEmpty())) {
            e = addIonLabelInformation(
                    fragLibReaderRows,
                    enableTerminalByPenultimateDecoyAnnotationShift
                    ); ree;
        }

        if (droppedFragmentChargeCount > 0) {
            qWarning() << qPrintable(S_GLOBAL_TIMER.elapsed())
                       << "Dropped"
                       << droppedFragmentChargeCount
                       << "fragments across"
                       << precursorsWithDroppedFragmentCharge.size()
                       << "precursors because fragment charge exceeded precursor charge while reading TSV";
        }

        ERR_RETURN
    }

    struct ArrowColView {
        const std::shared_ptr<arrow::Array> *arr = nullptr;
        arrow::Type::type typeId = arrow::Type::NA;
    };

    inline bool isNullAt(const std::shared_ptr<arrow::Array> &arr, int64_t idx) {
        return !arr || arr->IsNull(idx);
    }

    inline double readArrowDouble(const std::shared_ptr<arrow::Array> &arr, int64_t idx, double defVal) {
        if (isNullAt(arr, idx)) {
            return defVal;
        }
        switch (arr->type_id()) {
            case arrow::Type::DOUBLE:
                return static_cast<const arrow::DoubleArray &>(*arr).Value(idx);
            case arrow::Type::FLOAT:
                return static_cast<double>(static_cast<const arrow::FloatArray &>(*arr).Value(idx));
            case arrow::Type::INT64:
                return static_cast<double>(static_cast<const arrow::Int64Array &>(*arr).Value(idx));
            case arrow::Type::INT32:
                return static_cast<double>(static_cast<const arrow::Int32Array &>(*arr).Value(idx));
            case arrow::Type::STRING: {
                const auto sv = static_cast<const arrow::StringArray &>(*arr).GetView(idx);
                return parseDoubleFast(sv, defVal);
            }
            case arrow::Type::LARGE_STRING: {
                const auto sv = static_cast<const arrow::LargeStringArray &>(*arr).GetView(idx);
                return parseDoubleFast(sv, defVal);
            }
            default:
                return defVal;
        }
    }

    inline int readArrowInt(const std::shared_ptr<arrow::Array> &arr, int64_t idx, int defVal) {
        if (isNullAt(arr, idx)) {
            return defVal;
        }
        switch (arr->type_id()) {
            case arrow::Type::INT32:
                return static_cast<const arrow::Int32Array &>(*arr).Value(idx);
            case arrow::Type::INT64:
                return static_cast<int>(static_cast<const arrow::Int64Array &>(*arr).Value(idx));
            case arrow::Type::INT16:
                return static_cast<int>(static_cast<const arrow::Int16Array &>(*arr).Value(idx));
            case arrow::Type::INT8:
                return static_cast<int>(static_cast<const arrow::Int8Array &>(*arr).Value(idx));
            case arrow::Type::UINT8:
                return static_cast<int>(static_cast<const arrow::UInt8Array &>(*arr).Value(idx));
            case arrow::Type::UINT16:
                return static_cast<int>(static_cast<const arrow::UInt16Array &>(*arr).Value(idx));
            case arrow::Type::UINT32:
                return static_cast<int>(static_cast<const arrow::UInt32Array &>(*arr).Value(idx));
            case arrow::Type::BOOL:
                return static_cast<const arrow::BooleanArray &>(*arr).Value(idx) ? 1 : 0;
            case arrow::Type::FLOAT:
                return static_cast<int>(static_cast<const arrow::FloatArray &>(*arr).Value(idx));
            case arrow::Type::DOUBLE:
                return static_cast<int>(static_cast<const arrow::DoubleArray &>(*arr).Value(idx));
            case arrow::Type::STRING: {
                const auto sv = static_cast<const arrow::StringArray &>(*arr).GetView(idx);
                return parseIntFast(sv, defVal);
            }
            case arrow::Type::LARGE_STRING: {
                const auto sv = static_cast<const arrow::LargeStringArray &>(*arr).GetView(idx);
                return parseIntFast(sv, defVal);
            }
            default:
                return defVal;
        }
    }

    inline int readArrowDecoy(const std::shared_ptr<arrow::Array> &arr, int64_t idx) {
        if (isNullAt(arr, idx)) {
            return -1;
        }
        switch (arr->type_id()) {
            case arrow::Type::BOOL:
                return static_cast<const arrow::BooleanArray &>(*arr).Value(idx) ? 1 : 0;
            case arrow::Type::INT64:
                return static_cast<const arrow::Int64Array &>(*arr).Value(idx) != 0 ? 1 : 0;
            case arrow::Type::INT32:
                return static_cast<const arrow::Int32Array &>(*arr).Value(idx) != 0 ? 1 : 0;
            case arrow::Type::INT8:
                return static_cast<const arrow::Int8Array &>(*arr).Value(idx) != 0 ? 1 : 0;
            case arrow::Type::UINT8:
                return static_cast<const arrow::UInt8Array &>(*arr).Value(idx) != 0 ? 1 : 0;
            case arrow::Type::STRING:
                return parseDecoyFast(static_cast<const arrow::StringArray &>(*arr).GetView(idx));
            case arrow::Type::LARGE_STRING:
                return parseDecoyFast(static_cast<const arrow::LargeStringArray &>(*arr).GetView(idx));
            default:
                return 0;
        }
    }

    inline std::string_view readArrowStringView(const std::shared_ptr<arrow::Array> &arr, int64_t idx) {
        if (isNullAt(arr, idx)) {
            return {};
        }
        switch (arr->type_id()) {
            case arrow::Type::STRING:
                return static_cast<const arrow::StringArray &>(*arr).GetView(idx);
            case arrow::Type::LARGE_STRING:
                return static_cast<const arrow::LargeStringArray &>(*arr).GetView(idx);
            default:
                return {};
        }
    }

    void parseParquetTableChunk(
            const std::shared_ptr<arrow::Table> &table,
            const std::vector<int> &enumToProjIdx,
            bool hasDecoyColumn,
            bool isFirstChunk,
            TsvChunkResult *out
            ) {
        using namespace FragLibTsvReaderRowNamespace;

        if (!table || table->num_rows() <= 0) {
            return;
        }

        // Ensure each projected column is a single contiguous array via CombineChunks
        std::vector<std::shared_ptr<arrow::Array>> cols(enumToProjIdx.size());
        for (size_t eIdx = 0; eIdx < enumToProjIdx.size(); ++eIdx) {
            const int pIdx = enumToProjIdx[eIdx];
            if (pIdx >= 0) {
                const auto chunked = table->column(pIdx);
                if (chunked->num_chunks() == 1) {
                    cols[eIdx] = chunked->chunk(0);
                } else {
                    auto combined = arrow::Concatenate(chunked->chunks());
                    if (combined.ok()) {
                        cols[eIdx] = std::move(combined).ValueOrDie();
                    }
                }
            }
        }

        const auto &arrPrecMz = cols[static_cast<size_t>(FragLibTsvColumn::PrecursorMz)];
        const auto &arrProdMz = cols[static_cast<size_t>(FragLibTsvColumn::ProductMz)];
        const auto &arrTr     = cols[static_cast<size_t>(FragLibTsvColumn::TrRecalibrated)];
        const auto &arrIm     = cols[static_cast<size_t>(FragLibTsvColumn::IonMobility)];
        const auto &arrInt    = cols[static_cast<size_t>(FragLibTsvColumn::LibraryIntensity)];
        const auto &arrDecoy  = cols[static_cast<size_t>(FragLibTsvColumn::Decoy)];
        const auto &arrModPep = cols[static_cast<size_t>(FragLibTsvColumn::ModifiedPeptide)];
        const auto &arrPrecCh = cols[static_cast<size_t>(FragLibTsvColumn::PrecursorCharge)];
        const auto &arrFragTp = cols[static_cast<size_t>(FragLibTsvColumn::FragmentType)];
        const auto &arrFragCh = cols[static_cast<size_t>(FragLibTsvColumn::FragmentCharge)];
        const auto &arrFragSr = cols[static_cast<size_t>(FragLibTsvColumn::FragmentSeriesNumber)];
        const auto &arrProt   = cols[static_cast<size_t>(FragLibTsvColumn::ProteinGroup)];

        PrecursorAccum cur;
        bool startedFirst = false;
        bool movedFirstToComplete = false;
        char numBuf[32];

        const int64_t nRows = table->num_rows();
        for (int64_t r = 0; r < nRows; ++r) {
            std::string_view modPepSv = normalizeModPepSv(readArrowStringView(arrModPep, r));
            const int precursorCharge = readArrowInt(arrPrecCh, r, -1);
            const double productMz = readArrowDouble(arrProdMz, r, -1.0);
            const int fragmentCharge = readArrowInt(arrFragCh, r, -1);

            if (productMz > 0.0 && fragmentCharge > precursorCharge) {
                out->droppedFragmentChargeCount++;
                out->precursorsWithDroppedFragmentCharge.insert(
                    QString::fromUtf8(modPepSv.data(), static_cast<int>(modPepSv.size()))
                    + QLatin1Char('|')
                    + QString::number(precursorCharge)
                );
                continue;
            }

            if (!cur.hasData) {
                cur.reset(modPepSv, precursorCharge);
                startedFirst = true;
            } else if (cur.precursorCharge != precursorCharge || cur.modPep != modPepSv) {
                if (!isFirstChunk && !movedFirstToComplete) {
                    out->hasFirst = true;
                    out->singlePrecursor = false;
                    out->first = std::move(cur);
                    movedFirstToComplete = true;
                } else {
                    FragLibReaderRow row;
                    if (cur.finalize(&row)) {
                        out->completeRows.push_back(std::move(row));
                    }
                }
                cur.reset(modPepSv, precursorCharge);
            }

            if (productMz < 1.0) {
                continue;
            }

            const double precursorMz = readArrowDouble(arrPrecMz, r, -1.0);
            const double trRecal = readArrowDouble(arrTr, r, -1.0);
            const double ionMob = readArrowDouble(arrIm, r, -1.0);
            const double libInt = readArrowDouble(arrInt, r, -1.0);
            const int decoy = !hasDecoyColumn ? 0 : readArrowDecoy(arrDecoy, r);
            const int fragSerNum = readArrowInt(arrFragSr, r, -1);
            const std::string_view fragTypeSv = readArrowStringView(arrFragTp, r);
            const std::string_view protGrpSv = readArrowStringView(arrProt, r);

            if (fragmentCharge > 0) {
                if (!cur.labelsBuf.empty()) {
                    cur.labelsBuf.push_back(';');
                }
                cur.labelsBuf.append(fragTypeSv.data(), fragTypeSv.size());
                const auto serRes = std::to_chars(numBuf, numBuf + sizeof(numBuf), fragSerNum);
                cur.labelsBuf.append(numBuf, serRes.ptr);
                if (fragmentCharge != 1) {
                    cur.labelsBuf.push_back('^');
                    const auto chRes = std::to_chars(numBuf, numBuf + sizeof(numBuf), fragmentCharge);
                    cur.labelsBuf.append(numBuf, chRes.ptr);
                }
            }

            cur.mzVals.push_back(static_cast<float>(productMz));
            cur.intensityVals.push_back(static_cast<float>(libInt));
            cur.iRT = static_cast<float>(trRecal);
            cur.iM = static_cast<float>(ionMob);
            cur.precursorMz = static_cast<float>(precursorMz);
            cur.decoy = decoy;
            cur.proteinGroups.assign(protGrpSv.data(), protGrpSv.size());
        }

        if (cur.hasData) {
            if (!isFirstChunk && startedFirst && !movedFirstToComplete) {
                out->hasFirst = true;
                out->singlePrecursor = true;
                out->first = std::move(cur);
            } else {
                out->hasLast = true;
                out->last = std::move(cur);
            }
        }
    }

    template <typename Container>
    Err readParquetTsvFormat(
            const QString &parquetFilePath,
            bool enableTerminalByPenultimateDecoyAnnotationShift,
            Container *fragLibReaderRows
            ) {
        ERR_INIT
        using namespace FragLibTsvReaderRowNamespace;

        arrow::fs::LocalFileSystem fileSystem;
        auto fileRes = fileSystem.OpenInputFile(parquetFilePath.toStdString());
        if (!fileRes.ok()) {
            return Error::eFileError;
        }
        const std::shared_ptr<arrow::io::RandomAccessFile> input = std::move(fileRes).ValueOrDie();
        auto readerRes = parquet::arrow::OpenFile(input, arrow::default_memory_pool());
        if (!readerRes.ok()) {
            return Error::eFileError;
        }
        std::unique_ptr<parquet::arrow::FileReader> arrowReader = std::move(readerRes).ValueOrDie();

        std::shared_ptr<arrow::Schema> schema;
        if (!arrowReader->GetSchema(&schema).ok() || !schema) {
            return Error::eError;
        }

        QVector<QString> header;
        header.reserve(schema->num_fields());
        for (int i = 0; i < schema->num_fields(); ++i) {
            header.push_back(QString::fromStdString(schema->field(i)->name()));
        }

        // Fall back to pre-grouped .fragLibFF Parquet format if this parquet file uses that schema
        if (header.contains(FragLibReaderNamespace::PEP_SEQ_CHRG_KEY)
            && header.contains(FragLibReaderNamespace::MZ_VALS)
            && header.contains(FragLibReaderNamespace::INTENSITY_VALS)) {
            arrowReader.reset();
            return ParquetReader::read(parquetFilePath, fragLibReaderRows);
        }

        const QVector<FragLibTsvColumnBinding> headerColumns = buildHeaderColumns(header);
        e = ErrorUtils::isTrue(!headerColumns.isEmpty()); ree;
        const bool hasDecoyColumn = hasHeaderColumn(headerColumns, FragLibTsvColumn::Decoy);
        if (!hasDecoyColumn) {
            qWarning() << qPrintable(S_GLOBAL_TIMER.elapsed())
                       << "Library Parquet is missing the" << DECOY
                       << "column; assuming all entries are non-decoys";
        }

        std::vector<int> projectedColIndices;
        projectedColIndices.reserve(static_cast<size_t>(headerColumns.size()));
        std::vector<int> enumToProjIdx(12, -1);
        for (const FragLibTsvColumnBinding &b : headerColumns) {
            const int projIdx = static_cast<int>(projectedColIndices.size());
            projectedColIndices.push_back(b.headerIndex);
            enumToProjIdx[static_cast<size_t>(b.column)] = projIdx;
        }

        const int numRowGroups = arrowReader->num_row_groups();
        if (numRowGroups <= 0) {
            ERR_RETURN
        }

        std::vector<TsvChunkResult> results(static_cast<size_t>(numRowGroups));
        const int poolThreads = std::max(1, ParallelUtils::globalThreadPoolThreadCount());
        if (numRowGroups == 1 || poolThreads <= 1) {
            for (int rg = 0; rg < numRowGroups; ++rg) {
                std::shared_ptr<arrow::Table> table;
                if (!arrowReader->ReadRowGroup(rg, projectedColIndices, &table).ok()) {
                    return Error::eError;
                }
                parseParquetTableChunk(table, enumToProjIdx, hasDecoyColumn, rg == 0, &results[static_cast<size_t>(rg)]);
            }
        } else {
            arrowReader.reset();
            const int threads = std::max(1, std::min(numRowGroups, poolThreads));
            std::atomic<int> nextRg{0};
            std::atomic<bool> hadError{false};
            const std::string pathStd = parquetFilePath.toStdString();

            QVector<QFuture<void>> futures;
            futures.reserve(threads);
            for (int t = 0; t < threads; ++t) {
                futures.push_back(QtConcurrent::run([&]() {
                    arrow::fs::LocalFileSystem localFs;
                    auto localIn = localFs.OpenInputFile(pathStd);
                    if (!localIn.ok()) {
                        hadError.store(true, std::memory_order_relaxed);
                        return;
                    }
                    auto localReaderRes = parquet::arrow::OpenFile(std::move(localIn).ValueOrDie(), arrow::default_memory_pool());
                    if (!localReaderRes.ok()) {
                        hadError.store(true, std::memory_order_relaxed);
                        return;
                    }
                    std::unique_ptr<parquet::arrow::FileReader> localReader = std::move(localReaderRes).ValueOrDie();
                    while (!hadError.load(std::memory_order_relaxed)) {
                        const int rg = nextRg.fetch_add(1, std::memory_order_relaxed);
                        if (rg >= numRowGroups) {
                            break;
                        }
                        std::shared_ptr<arrow::Table> table;
                        if (!localReader->ReadRowGroup(rg, projectedColIndices, &table).ok()) {
                            hadError.store(true, std::memory_order_relaxed);
                            return;
                        }
                        parseParquetTableChunk(table, enumToProjIdx, hasDecoyColumn, rg == 0, &results[static_cast<size_t>(rg)]);
                    }
                }));
            }
            for (QFuture<void> &f : futures) {
                f.waitForFinished();
            }
            if (hadError.load(std::memory_order_relaxed)) {
                return Error::eError;
            }
        }

        int estimatedRows = 2;
        int droppedFragmentChargeCount = 0;
        QSet<QString> precursorsWithDroppedFragmentCharge;
        for (const TsvChunkResult &r : results) {
            estimatedRows += r.completeRows.size() + 2;
            droppedFragmentChargeCount += r.droppedFragmentChargeCount;
            precursorsWithDroppedFragmentCharge.unite(r.precursorsWithDroppedFragmentCharge);
        }
        fragLibReaderRows->reserve(estimatedRows);

        PrecursorAccum active;
        for (TsvChunkResult &r : results) {
            if (r.hasFirst) {
                if (active.hasData && active.precursorCharge == r.first.precursorCharge && active.modPep == r.first.modPep) {
                    active.mergeFrom(r.first);
                } else {
                    if (active.hasData) {
                        FragLibReaderRow row;
                        if (active.finalize(&row)) {
                            fragLibReaderRows->push_back(std::move(row));
                        }
                    }
                    active = std::move(r.first);
                }
                if (!r.singlePrecursor) {
                    FragLibReaderRow row;
                    if (active.finalize(&row)) {
                        fragLibReaderRows->push_back(std::move(row));
                    }
                    active.hasData = false;
                }
            }
            for (FragLibReaderRow &row : r.completeRows) {
                fragLibReaderRows->push_back(std::move(row));
            }
            if (r.hasLast) {
                active = std::move(r.last);
            }
        }
        if (active.hasData) {
            FragLibReaderRow row;
            if (active.finalize(&row)) {
                fragLibReaderRows->push_back(std::move(row));
            }
        }

        if (!fragLibReaderRows->isEmpty()
            && (fragLibReaderRows->front().ionLabels.contains("-1^") || fragLibReaderRows->front().ionLabels.isEmpty())) {
            e = addIonLabelInformation(
                    fragLibReaderRows,
                    enableTerminalByPenultimateDecoyAnnotationShift
                    ); ree;
        }

        if (droppedFragmentChargeCount > 0) {
            qWarning() << qPrintable(S_GLOBAL_TIMER.elapsed())
                       << "Dropped"
                       << droppedFragmentChargeCount
                       << "fragments across"
                       << precursorsWithDroppedFragmentCharge.size()
                       << "precursors because fragment charge exceeded precursor charge while reading Parquet library";
        }

        ERR_RETURN
    }

}//namespace
Err FragLibTsvReader::getFragLibReaderRows(
        const QString &tsvFilePath,
        QList<FragLibReaderRow> *fragLibReaderRows
        ) {

    ERR_INIT

    using namespace FragLibTsvReaderRowNamespace;

    e = ErrorUtils::fileExists(tsvFilePath); ree;

    m_tsvFilePath = tsvFilePath;

    m_fragLibReaderRows.clear();

    QFileInfo fi(tsvFilePath);
    const QString fileSuffix = fi.suffix();

    e = ErrorUtils::isTrue(
            FragLibTsvReaderRowNamespace::FRAG_LIB_TSV_SUFFIX == fileSuffix,
            eFileIncorrectTypeError
    ); ree;

    fragLibReaderRows->clear();

    return readTsvMapped(tsvFilePath, m_enableTerminalByPenultimateDecoyAnnotationShift, fragLibReaderRows);
}

Err FragLibTsvReader::getFragLibReaderRows(
        const QString &tsvFilePath,
        QVector<FragLibReaderRow> *fragLibReaderRows
        ) {

    ERR_INIT

    using namespace FragLibTsvReaderRowNamespace;

    e = ErrorUtils::fileExists(tsvFilePath); ree;

    m_tsvFilePath = tsvFilePath;

    m_fragLibReaderRows.clear();

    QFileInfo fi(tsvFilePath);
    const QString fileSuffix = fi.suffix();

    e = ErrorUtils::isTrue(
            FragLibTsvReaderRowNamespace::FRAG_LIB_TSV_SUFFIX == fileSuffix,
            eFileIncorrectTypeError
    ); ree;

    fragLibReaderRows->clear();

    return readTsvMapped(tsvFilePath, m_enableTerminalByPenultimateDecoyAnnotationShift, fragLibReaderRows);
}

Err FragLibTsvReader::getFragLibReaderRowsFromParquet(
        const QString &parquetFilePath,
        QList<FragLibReaderRow> *fragLibReaderRows
        ) {

    ERR_INIT

    e = ErrorUtils::fileExists(parquetFilePath); ree;

    m_tsvFilePath = parquetFilePath;
    m_fragLibReaderRows.clear();

    QFileInfo fi(parquetFilePath);
    e = ErrorUtils::isTrue(
            fi.suffix().compare(FragLibReaderNamespace::FRAG_LIB_PARQUET_SUFFIX, Qt::CaseInsensitive) == 0,
            eFileIncorrectTypeError
    ); ree;

    fragLibReaderRows->clear();

    return readParquetTsvFormat(parquetFilePath, m_enableTerminalByPenultimateDecoyAnnotationShift, fragLibReaderRows);
}

Err FragLibTsvReader::getFragLibReaderRowsFromParquet(
        const QString &parquetFilePath,
        QVector<FragLibReaderRow> *fragLibReaderRows
        ) {

    ERR_INIT

    e = ErrorUtils::fileExists(parquetFilePath); ree;

    m_tsvFilePath = parquetFilePath;
    m_fragLibReaderRows.clear();

    QFileInfo fi(parquetFilePath);
    e = ErrorUtils::isTrue(
            fi.suffix().compare(FragLibReaderNamespace::FRAG_LIB_PARQUET_SUFFIX, Qt::CaseInsensitive) == 0,
            eFileIncorrectTypeError
    ); ree;

    fragLibReaderRows->clear();

    return readParquetTsvFormat(parquetFilePath, m_enableTerminalByPenultimateDecoyAnnotationShift, fragLibReaderRows);
}

void FragLibTsvReader::setEnableTerminalByPenultimateDecoyAnnotationShift(bool enable) {
    m_enableTerminalByPenultimateDecoyAnnotationShift = enable;
}

Err FragLibTsvReader::inferIonLabelsForTest(
        const QVector<float> &mzValsToPair,
        const PeptideStringWithMods &peptideStringWithMods,
        bool isDecoy,
        int charge,
        bool enableTerminalByPenultimateDecoyAnnotationShift,
        QString *ionLabels
        ) {

    return matchMzValsToIonType(
            mzValsToPair,
            peptideStringWithMods,
            isDecoy,
            charge,
            enableTerminalByPenultimateDecoyAnnotationShift,
            ionLabels
            );
}

Err FragLibTsvReader::convertFragLibTsvReaderRowsToFragLibReaderRow(
    const FragLibTsvReaderRow &tsvRow
    ) {

    ERR_INIT
    const QString peptideSequenceChargeKey = tsvRow.modifiedPeptide + "|" + QString::number(tsvRow.precursorCharge);
    if (m_currentPeptide.isEmpty()) {
        m_currentPeptide = peptideSequenceChargeKey;
    }

    if (m_currentPeptide != peptideSequenceChargeKey) {

        QVector<float> intensityValsNormalized;
        e = normalizeIntensityValues(
                   m_intensityCurrent,
                   &intensityValsNormalized
                   ); ree;

        FragLibReaderRow fragLibReaderRow;
        fragLibReaderRow.precursorCharge = m_precursorChargeCurrent;
        fragLibReaderRow.iRT = m_irtCurrent;
        fragLibReaderRow.iM = m_ionMobilityCurrent;
        fragLibReaderRow.intensityVals = intensityValsNormalized;
        fragLibReaderRow.mzVals = m_mzValsCurrent;
        fragLibReaderRow.ionLabels = m_labelsCurrent.join(S_GLOBAL_SETTINGS.SEPARATOR);
        fragLibReaderRow.isDecoy = m_decoyCurrent;
        fragLibReaderRow.peptideSequenceChargeKey = m_currentPeptide;
        fragLibReaderRow.proteinGroups = m_proteinGroupsCurrent;
        fragLibReaderRow.mass = (m_precursorMzCurrent * static_cast<float>(m_precursorChargeCurrent))
                                - (ChemConstants::PROTON * m_precursorChargeCurrent);

        m_fragLibReaderRows.push_back(fragLibReaderRow);

        m_intensityCurrent.clear();
        m_mzValsCurrent.clear();
        m_labelsCurrent.clear();
        m_currentPeptide = peptideSequenceChargeKey;
        m_proteinGroupsCurrent.clear();
    }

    if (tsvRow.productMz < 1.0) {
        ERR_RETURN
    }

    QString ionLabel = tsvRow.fragmentType + QString::number(tsvRow.fragmentSeriesNumber);
    ionLabel += tsvRow.fragmentCharge == 1 ? "" : "^" + QString::number(tsvRow.fragmentCharge);

    if (tsvRow.fragmentCharge > 0) {
        m_labelsCurrent.push_back(ionLabel);
    }
    m_mzValsCurrent.push_back(static_cast<float>(tsvRow.productMz));
    m_intensityCurrent.push_back(static_cast<float>(tsvRow.libraryIntensity));
    m_irtCurrent = static_cast<float>(tsvRow.trRecalibrated);
    m_ionMobilityCurrent = static_cast<float>(tsvRow.ionMobility);
    m_precursorChargeCurrent = tsvRow.precursorCharge;
    m_precursorMzCurrent = static_cast<float>(tsvRow.precursorMz);
    m_decoyCurrent = tsvRow.decoy;
    m_proteinGroupsCurrent = tsvRow.proteinGroups;

    ERR_RETURN
}
