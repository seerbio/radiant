//
// Created by anichols on 4/3/23.
//

#include "FragLibReader.h"
#include "AminoAcids.h"
#include "FragLibTsvReader.h"
#include "PeptideStringWithMods.h"
#include "SpecLibReader.h"

#include <QElapsedTimer>
#include <QFileInfo>
#include <QtConcurrent/QtConcurrent>
#include <algorithm>
#include <cstdint>
#include <utility>
#include <vector>

#include "ParallelUtils.h"

namespace {

    bool hasValidSequence(const FragLibReaderRow &fragLibReaderRow) {
        if (fragLibReaderRow.sequenceValidated != 0) {
            return fragLibReaderRow.sequenceValidated > 0;
        }

        const QStringList keySplit = fragLibReaderRow.peptideSequenceChargeKey.split(
            S_GLOBAL_SETTINGS.MODIFICATION_INTERNAL_SEP,
            Qt::SkipEmptyParts
            );

        if (keySplit.size() != 2) {
            return false;
        }

        const PeptideString sequenceNoMods = PeptideStringWithMods(keySplit.front()).removeUniModChars();
        return AminoAcids::validPeptideSequence(sequenceNoMods);
    }

    template <typename Container>
    void filterInvalidSequenceEntries(Container *fragLibReaderRows) {
        const int n = fragLibReaderRows->size();
        if (n < 4096) {
            const auto terminator = std::remove_if(
                fragLibReaderRows->begin(),
                fragLibReaderRows->end(),
                [](const FragLibReaderRow &fragLibReaderRow) {
                    return !hasValidSequence(fragLibReaderRow);
                }
                );
            fragLibReaderRows->erase(terminator, fragLibReaderRows->end());
            return;
        }

        std::vector<uint8_t> keep(static_cast<std::size_t>(n), 1);
        const int chunks = std::min(n, ParallelUtils::globalThreadPoolThreadCount());
        const int chunkSize = (n + chunks - 1) / chunks;
        QVector<QFuture<void>> futures;
        futures.reserve(chunks);
        for (int c = 0; c < chunks; ++c) {
            const int start = c * chunkSize;
            const int end = std::min(n, start + chunkSize);
            if (start >= end) {
                break;
            }
            futures.push_back(QtConcurrent::run([fragLibReaderRows, &keep, start, end]() {
                for (int i = start; i < end; ++i) {
                    keep[static_cast<std::size_t>(i)] = hasValidSequence(fragLibReaderRows->at(i)) ? 1 : 0;
                }
            }));
        }
        for (auto &f : futures) {
            f.waitForFinished();
        }

        bool anyRemoved = false;
        for (int i = 0; i < n; ++i) {
            if (!keep[static_cast<std::size_t>(i)]) {
                anyRemoved = true;
                break;
            }
        }
        if (!anyRemoved) {
            return;
        }

        int writeIdx = 0;
        for (int i = 0; i < n; ++i) {
            if (keep[static_cast<std::size_t>(i)]) {
                if (writeIdx != i) {
                    (*fragLibReaderRows)[writeIdx] = std::move((*fragLibReaderRows)[i]);
                }
                ++writeIdx;
            }
        }
        if (writeIdx < n) {
            fragLibReaderRows->erase(fragLibReaderRows->begin() + writeIdx, fragLibReaderRows->end());
        }
    }

}

Err FragLibReader::getFragLibReaderRows(
        const QString &fragLibFilePath,
        bool useAlternativeDecoys,
        QList<FragLibReaderRow> *fragLibReaderRows
        ) {

    ERR_INIT

    e = ErrorUtils::fileExists(fragLibFilePath); ree;

    QFileInfo fi(fragLibFilePath);
    const QString fileSuffix = fi.suffix();

    const QStringList viableFileExtensions = {
            FragLibReaderNamespace::FRAG_LIB_FF_SUFFIX.toLower(),
            FragLibReaderNamespace::FRAG_LIB_TSV_FF_SUFFIX.toLower(),
            FragLibReaderNamespace::FRAG_LIB_PARQUET_SUFFIX.toLower(),
            FragLibReaderNamespace::SPEC_LIB_CSV_FF_SUFFIX.toLower()
    };

    e = ErrorUtils::isTrue(
            viableFileExtensions.contains(fileSuffix.toLower()),
            eFileIncorrectTypeError
            ); ree;

    fragLibReaderRows->clear();

    QElapsedTimer et;
    et.start();

    if (fragLibFilePath.endsWith(S_GLOBAL_SETTINGS.DOT_FRAGLIB_FF)) {
        e = ParquetReader::read(
                fragLibFilePath,
                fragLibReaderRows
        ); ree;
    }

    else if (fragLibFilePath.endsWith(S_GLOBAL_SETTINGS.DOT_SPECLIB)) {
        e = SpecLibReader::getFragLibReaerRows(
                fragLibFilePath,
                fragLibReaderRows
        ); ree;
    }
    else if (fragLibFilePath.endsWith(S_GLOBAL_SETTINGS.DOT_TSV)){
            FragLibTsvReader fragLibTsvReader;
            fragLibTsvReader.setEnableTerminalByPenultimateDecoyAnnotationShift(useAlternativeDecoys);
            e = fragLibTsvReader.getFragLibReaderRows(
                    fragLibFilePath,
                    fragLibReaderRows
                    ); ree;
    }
    else if (fragLibFilePath.endsWith(S_GLOBAL_SETTINGS.DOT_PARQUET, Qt::CaseInsensitive)) {
            FragLibTsvReader fragLibTsvReader;
            fragLibTsvReader.setEnableTerminalByPenultimateDecoyAnnotationShift(useAlternativeDecoys);
            e = fragLibTsvReader.getFragLibReaderRowsFromParquet(
                    fragLibFilePath,
                    fragLibReaderRows
                    ); ree;
    }

    const int countBeforeFilter = fragLibReaderRows->size();
    filterInvalidSequenceEntries(fragLibReaderRows);
    const int invalidSequenceCount = countBeforeFilter - fragLibReaderRows->size();
    if (invalidSequenceCount > 0) {
        qWarning() << qPrintable(S_GLOBAL_TIMER.elapsed())
                   << "Dropped"
                   << invalidSequenceCount
                   << "library entries with invalid peptide sequences";
    }

    qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed()) << "MS2 Predictions count:" << fragLibReaderRows->size() << "retrieved in" << et.elapsed() << "mSec";
    ERR_RETURN
}

Err FragLibReader::getFragLibReaderRows(
        const QString &fragLibFilePath,
        bool useAlternativeDecoys,
        QVector<FragLibReaderRow> *fragLibReaderRows
        ) {

    ERR_INIT

    e = ErrorUtils::fileExists(fragLibFilePath); ree;

    QFileInfo fi(fragLibFilePath);
    const QString fileSuffix = fi.suffix();

    const QStringList viableFileExtensions = {
            FragLibReaderNamespace::FRAG_LIB_FF_SUFFIX.toLower(),
            FragLibReaderNamespace::FRAG_LIB_TSV_FF_SUFFIX.toLower(),
            FragLibReaderNamespace::FRAG_LIB_PARQUET_SUFFIX.toLower(),
            FragLibReaderNamespace::SPEC_LIB_CSV_FF_SUFFIX.toLower()
    };

    e = ErrorUtils::isTrue(
            viableFileExtensions.contains(fileSuffix.toLower()),
            eFileIncorrectTypeError
            ); ree;

    fragLibReaderRows->clear();

    QElapsedTimer et;
    et.start();

    if (fragLibFilePath.endsWith(S_GLOBAL_SETTINGS.DOT_FRAGLIB_FF)) {
        e = ParquetReader::read(
                fragLibFilePath,
                fragLibReaderRows
        ); ree;
    }

    else if (fragLibFilePath.endsWith(S_GLOBAL_SETTINGS.DOT_SPECLIB)) {
        e = SpecLibReader::getFragLibReaerRows(
                fragLibFilePath,
                fragLibReaderRows
        ); ree;
    }
    else if (fragLibFilePath.endsWith(S_GLOBAL_SETTINGS.DOT_TSV)){
            FragLibTsvReader fragLibTsvReader;
            fragLibTsvReader.setEnableTerminalByPenultimateDecoyAnnotationShift(useAlternativeDecoys);
            e = fragLibTsvReader.getFragLibReaderRows(
                    fragLibFilePath,
                    fragLibReaderRows
                    ); ree;
    }
    else if (fragLibFilePath.endsWith(S_GLOBAL_SETTINGS.DOT_PARQUET, Qt::CaseInsensitive)) {
            FragLibTsvReader fragLibTsvReader;
            fragLibTsvReader.setEnableTerminalByPenultimateDecoyAnnotationShift(useAlternativeDecoys);
            e = fragLibTsvReader.getFragLibReaderRowsFromParquet(
                    fragLibFilePath,
                    fragLibReaderRows
                    ); ree;
    }

    const int countBeforeFilter = fragLibReaderRows->size();
    filterInvalidSequenceEntries(fragLibReaderRows);
    const int invalidSequenceCount = countBeforeFilter - fragLibReaderRows->size();
    if (invalidSequenceCount > 0) {
        qWarning() << qPrintable(S_GLOBAL_TIMER.elapsed())
                   << "Dropped"
                   << invalidSequenceCount
                   << "library entries with invalid peptide sequences";
    }

    qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed()) << "MS2 Predictions count:" << fragLibReaderRows->size() << "retrieved in" << et.elapsed() << "mSec";
    ERR_RETURN
}
