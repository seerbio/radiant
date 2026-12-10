
#include "MsReaderMzMLMapped.h"

#include "ErrorUtils.h"
#include "ParallelUtils.h"
#include "MzMLChunkSizing.h"
#include "SqlUtils.h"

#include <QCoreApplication>
#include <QFile>
#include <QMap>
#include <QXmlStreamReader>

#include <zlib.h>

#include <algorithm>
#include <atomic>
#include <cstring>
#include <iostream>
#include <vector>
#include <QDebug>
#include <QFileInfo>
#ifdef __linux__
#include <sys/mman.h>
#include <unistd.h>
#endif


const QString scanKey = QStringLiteral("scan");

const QString dataProcessingElementName = QStringLiteral("<dataProcessing");
const QString mzmlElementName = QStringLiteral("<mzML ");
const QString offsetElementName = QStringLiteral("<offset ");
const QString peaksElementName = QStringLiteral("<peaks ");
const QString spectrumElementName = QStringLiteral("<spectrum ");
const QString spectrumElementEndName = QStringLiteral("</spectrum");
const QString binaryElementName = QStringLiteral("<binary>");
const QString binaryElementEndName = QStringLiteral("</binary>");

const QString BASEPEAK_INTENSITY = QStringLiteral("MS:1000505");
const QString BINARY_DATA_ARRAY = QStringLiteral("binaryDataArray");
const QString BINARY_DATA_ARRAY_LIST = QStringLiteral("binaryDataArrayList");
const QString BINARY = QStringLiteral("binary");
const QString CHARGE_STATE = QStringLiteral("MS:1000041");
const QString COLLISION_ENERGY = QStringLiteral("MS:1000045");
const QString ACCESSION = QStringLiteral("accession");
const QString NAME = QStringLiteral("name");
const QString VALUE = QStringLiteral("value");
const QString BIT64_FLOAT = QStringLiteral("MS:1000523");
const QString BIT32_FLOAT = QStringLiteral("MS:1000521");
const QString FILTER_STRING = QStringLiteral("MS:1000512");
const QString FAIMS_VOLTAGE = QStringLiteral("MS:1001581");
const QString INTENSITY_ARRAY = QStringLiteral("MS:1000515");
const QString NO_COMPRESSION = QStringLiteral("MS:1000576");
const QString MS_LEVEL = QStringLiteral("MS:1000511");
const QString MZ_ARRAY = QStringLiteral("MS:1000514");
const QString PRECURSOR = QStringLiteral("precursor");
const QString SCAN = QStringLiteral("scan");
const QString SCAN_START_TIME = QStringLiteral("MS:1000016");
const QString TIC = QStringLiteral("MS:1000285");
const QString UNIT_ACCESSION = QStringLiteral("unitAccession");
const QString ZLIB_COMPRESSION = QStringLiteral("MS:1000574");

const QString MILLISECOND = QStringLiteral("UO:0000028");
const QString SECOND = QStringLiteral("UO:0000010");
const QString MINUTE = QStringLiteral("UO:0000031");
const QString MZ = QStringLiteral("MS:1000040");

const QString  PRECURSOR_TARGET_MZ = QStringLiteral("MS:1000827");
const QString  PRECURSOR_LOWER_WINDOW_OFFSET = QStringLiteral("MS:1000828");
const QString  PRECURSOR_UPPER_WINDOW_OFFSET = QStringLiteral("MS:1000829");

static float scanTimeToSeconds(float scanTime, const QString &unitName) {
    if (unitName.contains(QStringLiteral("millisecond"), Qt::CaseInsensitive)) {
        return scanTime / 1000.0f;
    }
    if (unitName.contains(QStringLiteral("minute"), Qt::CaseInsensitive)) {
        return scanTime * 60.0f;
    }
    return scanTime;
}


enum TYPES {
    FLOAT32 = 0,
    FLOAT64,
    NULL_TYPE
};


enum COMPRESSION {
    ZLIB = 0,
    NO_COMPRESS,
    NULL_COMPRESSION
};


enum SPECTRUM_TYPE {
    MZ_ARR = 0,
    INTENSITY_ARR,
    NULL_SPECTRUM_TYPE
};


class Q_DECL_HIDDEN MsReaderMzMLMapped::PrivateData  {

public:

    PrivateData(
            QMap<ScanNumber, MsScanInfo> *msScanInfo,
            QMap<ScanNumber, ScanPoints> *scanPoints
                );

    ~PrivateData();

    Err openFile(const QString& filename);
    Err closeFile();

    [[nodiscard]] bool isScanNumberValid(int scanNumber) const;

public:
    QMap<ScanNumber, MsScanInfo> *m_msScanInfo;
    QMap<ScanNumber, ScanPoints> *m_scanPoints;

};

MsReaderMzMLMapped::PrivateData::PrivateData(
        QMap<ScanNumber, MsScanInfo> *msScanInfo,
        QMap<ScanNumber, ScanPoints> *scanPoints
        )
: m_msScanInfo(msScanInfo)
, m_scanPoints(scanPoints) {}

MsReaderMzMLMapped::PrivateData::~PrivateData() {
    closeFile();
}

namespace {

    struct FileChunk {
        const char* data;
        size_t start;
        size_t end;
        size_t overlap;
    };

    QVector<FileChunk> buildFileChunks(
        qint64 fileSize,
        uchar* ucharData
        ) {

        QVector<FileChunk> fileChunks;

        const auto* data = reinterpret_cast<const char*>(ucharData);
        constexpr int kChunkOversubscription = 4;
        for (const auto &range : MzMLChunkSizing::ranges(data, static_cast<size_t>(fileSize), kChunkOversubscription)) {
            fileChunks.append({data, range.first, range.second, 0});
        }

        return fileChunks;
    }

    struct ReusableInflater {
        z_stream strm{};
        bool initialized = false;

        ReusableInflater() {
            strm.zalloc = Z_NULL;
            strm.zfree = Z_NULL;
            strm.opaque = Z_NULL;
            strm.avail_in = 0;
            strm.next_in = Z_NULL;
            initialized = (Z_OK == inflateInit2(&strm, 15));
        }

        ~ReusableInflater() {
            if (initialized) {
                inflateEnd(&strm);
            }
        }

        bool decompress(const QByteArray &input, QByteArray *output) {
            Q_ASSERT(output);
            output->resize(0);
            if (!initialized || input.isEmpty()) {
                return false;
            }
            if (Z_OK != inflateReset(&strm)) {
                return false;
            }

            strm.next_in = reinterpret_cast<z_const Bytef *>(const_cast<char *>(input.constData()));
            strm.avail_in = static_cast<uInt>(input.size());

            int cap = std::max(output->capacity(), std::max(4096, input.size() * 3));
            output->resize(cap);
            int totalOut = 0;
            int ret = Z_OK;

            do {
                if (totalOut == output->size()) {
                    output->resize(output->size() * 2);
                }
                const uInt space = static_cast<uInt>(output->size() - totalOut);
                strm.next_out = reinterpret_cast<Bytef *>(output->data() + totalOut);
                strm.avail_out = space;

                ret = inflate(&strm, Z_NO_FLUSH);
                switch (ret) {
                    case Z_NEED_DICT:
                    case Z_DATA_ERROR:
                    case Z_MEM_ERROR:
                    case Z_STREAM_ERROR:
                        output->resize(0);
                        return false;
                }
                totalOut += static_cast<int>(space - strm.avail_out);
            } while (ret != Z_STREAM_END && (strm.avail_out == 0 || strm.avail_in > 0));

            output->resize(totalOut);
            return ret == Z_STREAM_END;
        }
    };

    bool stringMatch(const QStringRef &s1, const QString &s2) {
        return (0 == QStringRef::compare(s1, s2, Qt::CaseInsensitive) );
    }

    void filterZeroIntensityQPoints(ScanPoints *vec) {

        const auto terminatorLogic = [](const ScanPoint &p){
            return MathUtils::tZero(p.y());
        };

        const auto terminator = std::remove_if(vec->begin(), vec->end(), terminatorLogic);
        vec->erase(terminator, vec->end());
    }

    QMap<QString, QString> parseAttributes(const QString& xmlString) {
        QMap<QString, QString> attributesMap;

        QXmlStreamReader xml(xmlString);
        bool elementProcessed = false;

        while (!xml.atEnd() && !xml.hasError()) {
            QXmlStreamReader::TokenType token = xml.readNext();
            if (token == QXmlStreamReader::StartElement) {
                elementProcessed = true;
                foreach (const QXmlStreamAttribute &attr, xml.attributes()) {
                    attributesMap.insert(attr.name().toString(), attr.value().toString());
                }
            }
        }

        // Suppress the premature end of document warning if we successfully processed the element
        if (xml.hasError() && !(xml.error() == QXmlStreamReader::PrematureEndOfDocumentError && elementProcessed)) {
            qWarning() << "XML error:" << xml.errorString();
        }

        return attributesMap;
    }

    Err parseStringForScanNumber(
        const QString& str,
        ScanNumber *scanNumber
        ) {

        ERR_INIT

        e = ErrorUtils::isNotEmpty(str); ree;

        QHash<QString, int> result;
        QStringList pairs = str.split(' ');

        for(const QString& pair : pairs) {
            QStringList keyValue = pair.split('=');
            if(keyValue.size() == 2) {
                bool ok;
                result[keyValue[0]] = keyValue[1].toInt(&ok);
                e = ErrorUtils::isTrue(ok); ree;
            }
        }

        *scanNumber = result.value(scanKey);
        ERR_RETURN
    }

    Err processSpectrumKey(
        const QString &str,
        ScanNumber *scanNumber
        ) {

        ERR_INIT

        const QMap<QString, QString> m = parseAttributes(str.trimmed());

        try {
            e = parseStringForScanNumber(
                m.value("id"),
                scanNumber
                );

            try {
                e = ErrorUtils::toInt(m.value("index"), scanNumber);
                *scanNumber += 1;
            }
            catch (std::exception &ex) {
                qCritical() << QString::fromStdString(ex.what());
                rrr(eValueError);
            }
        }
        catch (std::exception &ex) {
            qWarning() << QString::fromStdString(ex.what());
            rrr(eValueError);
        }

        ERR_RETURN
    }

    QPair<Err, QVector<QPair<MsScanInfo, ScanPoints>>> processChunk(const FileChunk& chunk) {

        ERR_INIT

        QVector<QPair<MsScanInfo, ScanPoints>> msScanInfosVsScanPoints;

        MsScanInfo msScanInfoLocal;
        ScanPoints scanPointsLocal;

        TYPES type = NULL_TYPE;
        COMPRESSION compression = COMPRESSION::NULL_COMPRESSION;
        SPECTRUM_TYPE spectrumType = SPECTRUM_TYPE::NULL_SPECTRUM_TYPE;

        QVector<double> mzValues;
        QVector<double> intensityValues;
        QVector<float> mzValuesFloat;
        QVector<float> intensityValuesFloat;
        bool mzIsFloat = false;
        bool intensityIsFloat = false;

        ReusableInflater inflater;
        QByteArray binaryDataOut;
        binaryDataOut.reserve(65536);
        QByteArray wrappedBinaryPayload;
        bool collectingWrappedBinaryPayload = false;

        auto decodeBinaryPayload = [&](const QByteArray &binaryData) {
            const QByteArray *payload = &binaryData;
            if (compression == COMPRESSION::ZLIB) {
                inflater.decompress(binaryData, &binaryDataOut);
                payload = &binaryDataOut;
            } else if (compression != COMPRESSION::NO_COMPRESS) {
                binaryDataOut.resize(0);
                payload = &binaryDataOut;
            }

            if (type == TYPES::FLOAT64) {
                const int count = payload->size() / static_cast<int>(sizeof(double));
                QVector<double> &dst = (spectrumType == SPECTRUM_TYPE::MZ_ARR) ? mzValues : intensityValues;
                if (spectrumType == SPECTRUM_TYPE::MZ_ARR || spectrumType == SPECTRUM_TYPE::INTENSITY_ARR) {
                    dst.resize(count);
                    if (count > 0) {
                        std::memcpy(dst.data(), payload->constData(), static_cast<size_t>(count) * sizeof(double));
                    }
                    if (spectrumType == SPECTRUM_TYPE::MZ_ARR) mzIsFloat = false;
                    else intensityIsFloat = false;
                }
            } else if (type == TYPES::FLOAT32) {
                const int count = payload->size() / static_cast<int>(sizeof(float));
                QVector<float> &dst = (spectrumType == SPECTRUM_TYPE::MZ_ARR) ? mzValuesFloat : intensityValuesFloat;
                if (spectrumType == SPECTRUM_TYPE::MZ_ARR || spectrumType == SPECTRUM_TYPE::INTENSITY_ARR) {
                    dst.resize(count);
                    if (count > 0) {
                        std::memcpy(dst.data(), payload->constData(), static_cast<size_t>(count) * sizeof(float));
                    }
                    if (spectrumType == SPECTRUM_TYPE::MZ_ARR) mzIsFloat = true;
                    else intensityIsFloat = true;
                }
            }
        };

#ifdef __linux__
        const size_t pageSize = static_cast<size_t>(std::max<long>(4096L, sysconf(_SC_PAGESIZE)));
        const size_t safeStart = ((chunk.start + pageSize - 1) / pageSize) * pageSize;
        const size_t safeEnd = (chunk.end / pageSize) * pageSize;
        size_t evictedUpTo = safeStart;
        constexpr size_t kEvictStride = 8ULL * 1024ULL * 1024ULL;
        auto evictInteriorUpTo = [&](size_t pos) {
            const size_t alignedPos = std::min(safeEnd, (pos / pageSize) * pageSize);
            if (alignedPos > evictedUpTo) {
                madvise(
                    const_cast<char *>(chunk.data) + evictedUpTo,
                    alignedPos - evictedUpTo,
                    MADV_DONTNEED);
                evictedUpTo = alignedPos;
            }
        };
#endif

        size_t lineStart = chunk.start;
        while (lineStart < chunk.end) {
            const void *nlPtr = std::memchr(chunk.data + lineStart, '\n', chunk.end - lineStart);
            const size_t nlPos = (nlPtr == nullptr)
                ? chunk.end
                : static_cast<size_t>(static_cast<const char *>(nlPtr) - chunk.data);
            size_t s = lineStart;
            size_t ePos = nlPos;
            lineStart = (nlPtr == nullptr) ? chunk.end : nlPos + 1;

#ifdef __linux__
            if (nlPos >= evictedUpTo + kEvictStride) {
                evictInteriorUpTo(nlPos);
            }
#endif

            while (s < ePos && static_cast<unsigned char>(chunk.data[s]) <= 0x20u) {
                ++s;
            }
            while (ePos > s && static_cast<unsigned char>(chunk.data[ePos - 1]) <= 0x20u) {
                --ePos;
            }
            if (s >= ePos) {
                continue;
            }

            const char *linePtr = chunk.data + s;
            const size_t lineLen = ePos - s;

            if (collectingWrappedBinaryPayload && chunk.data[s] != '<') {
                wrappedBinaryPayload.append(linePtr, static_cast<int>(lineLen));
                continue;
            }

            // Zero-copy fast path for <binary>...</binary> (~96% of mzML bytes)
            if (lineLen >= 17
                && std::memcmp(linePtr, "<binary>", 8) == 0
                && std::memcmp(linePtr + lineLen - 9, "</binary>", 9) == 0) {
                const QByteArray rawB64 = QByteArray::fromRawData(
                    linePtr + 8,
                    static_cast<int>(lineLen - 17));
                const QByteArray binaryData = QByteArray::fromBase64(rawB64);
                decodeBinaryPayload(binaryData);
                continue;
            }

            QString str = QString::fromLatin1(linePtr, static_cast<int>(lineLen));

            int binaryOpenPos = str.indexOf(QStringLiteral("<binary"));
            if (binaryOpenPos >= 0) {
                const int afterBinaryName = binaryOpenPos + 7;
                if (afterBinaryName >= str.size()
                    || (str.at(afterBinaryName) != QLatin1Char('>')
                        && !str.at(afterBinaryName).isSpace())) {
                    binaryOpenPos = -1;
                }
            }
            if (collectingWrappedBinaryPayload || binaryOpenPos >= 0) {
                const bool openingBinaryTag = !collectingWrappedBinaryPayload;
                const int payloadStart = collectingWrappedBinaryPayload
                    ? 0
                    : str.indexOf(QLatin1Char('>'), binaryOpenPos) + 1;
                if (openingBinaryTag && payloadStart <= 0) {
                    // Unsupported opening-tag layout: leave it to the existing
                    // line parser below rather than treating it as base64 data.
                    collectingWrappedBinaryPayload = false;
                    wrappedBinaryPayload.clear();
                } else {
                    const int binaryClosePos = str.indexOf(binaryElementEndName, payloadStart);
                    if (binaryClosePos >= 0) {
                        wrappedBinaryPayload.append(str.mid(payloadStart, binaryClosePos - payloadStart).toLatin1());
                        decodeBinaryPayload(QByteArray::fromBase64(wrappedBinaryPayload));
                        wrappedBinaryPayload.clear();
                        collectingWrappedBinaryPayload = false;
                        continue;
                    }

                    if (str.contains(spectrumElementEndName)) {
                        // Malformed/incomplete binary section. Drop only this
                        // payload and continue through normal spectrum handling.
                        wrappedBinaryPayload.clear();
                        collectingWrappedBinaryPayload = false;
                    } else {
                        wrappedBinaryPayload.append(str.mid(payloadStart).toLatin1());
                        collectingWrappedBinaryPayload = true;
                        continue;
                    }
                }
            }

            if (str.contains(spectrumElementName)) {
                e = processSpectrumKey(str, &msScanInfoLocal.scanNumber); rree;
            }
            else if (str.contains(MS_LEVEL)) {
                QMap<QString, QString> attributes = parseAttributes(str);
                e = ErrorUtils::toInt(
                    attributes.value("value"),
                    &msScanInfoLocal.msLevel
                ); rree;
            }
            else if (str.contains(SCAN_START_TIME)) {
                QMap<QString, QString> attributes = parseAttributes(str);

                e = ErrorUtils::toFloat(
                    attributes.value("value"),
                    &msScanInfoLocal.scanTime
                ); rree

                msScanInfoLocal.scanTime = scanTimeToSeconds(
                    msScanInfoLocal.scanTime,
                    attributes.value("unitName")
                );
            }
            else if (str.contains(PRECURSOR_TARGET_MZ)) {
                QMap<QString, QString> attributes = parseAttributes(str);
                e = ErrorUtils::toFloat(
                    attributes.value("value"),
                    &msScanInfoLocal.precursorTargetMz
                ); rree;
            }
            else if (str.contains(PRECURSOR_LOWER_WINDOW_OFFSET)) {
                QMap<QString, QString> attributes = parseAttributes(str);
                e = ErrorUtils::toFloat(
                    attributes.value("value"),
                    &msScanInfoLocal.isoWindowLower
                ); rree;
            }
            else if (str.contains(PRECURSOR_UPPER_WINDOW_OFFSET)) {
                QMap<QString, QString> attributes = parseAttributes(str);
                e = ErrorUtils::toFloat(
                    attributes.value("value"),
                    &msScanInfoLocal.isoWindowUpper
                ); rree;
            }
            else if (str.contains(COLLISION_ENERGY)) {
                QMap<QString, QString> attributes = parseAttributes(str);
                e = ErrorUtils::toFloat(
                    attributes.value("value"),
                    &msScanInfoLocal.collisionEnergy
                ); rree;
            }
            else if (str.contains(BIT64_FLOAT)) {
                type = TYPES::FLOAT64;
            }
            else if (str.contains(BIT32_FLOAT)) {
                type = TYPES::FLOAT32;
            }
            else if (str.contains(ZLIB_COMPRESSION)) {
                compression = COMPRESSION::ZLIB;
            }
            else if (str.contains(NO_COMPRESSION)) {
                compression = COMPRESSION::NO_COMPRESS;
            }
            else if (str.contains(MZ_ARRAY)) {
                spectrumType = SPECTRUM_TYPE::MZ_ARR;
            }
            else if (str.contains(INTENSITY_ARRAY)) {
                spectrumType = SPECTRUM_TYPE::INTENSITY_ARR;
            }
            else if (str.contains(binaryElementName)) {
                // Retain the legacy single-line parser as a fallback for
                // layouts that do not match the common raw or wrapped forms.
                str = str.replace(binaryElementName, "");
                str = str.replace(binaryElementEndName, "");
                decodeBinaryPayload(QByteArray::fromBase64(str.toLatin1()));
            }
            else if (str.contains(spectrumElementEndName)) {

                const int mzCount = mzIsFloat ? mzValuesFloat.size() : mzValues.size();
                const int intCount = intensityIsFloat ? intensityValuesFloat.size() : intensityValues.size();
                if (mzCount != intCount || msScanInfoLocal.scanNumber < 0) {
                    msScanInfoLocal = MsScanInfo();
                    scanPointsLocal = ScanPoints();
                    continue;
                }

                e = ErrorUtils::isEqual(mzCount, intCount); rree;

                scanPointsLocal.resize(mzCount);
                ScanPoint *dstPts = scanPointsLocal.data();
                if (mzIsFloat && intensityIsFloat) {
                    const float *mzSrc = mzValuesFloat.constData();
                    const float *intSrc = intensityValuesFloat.constData();
                    for (int idx = 0; idx < mzCount; ++idx) {
                        dstPts[idx] = ScanPoint(mzSrc[idx], intSrc[idx]);
                    }
                } else if (!mzIsFloat && intensityIsFloat) {
                    const double *mzSrc = mzValues.constData();
                    const float *intSrc = intensityValuesFloat.constData();
                    for (int idx = 0; idx < mzCount; ++idx) {
                        dstPts[idx] = ScanPoint(static_cast<float>(mzSrc[idx]), intSrc[idx]);
                    }
                } else if (mzIsFloat && !intensityIsFloat) {
                    const float *mzSrc = mzValuesFloat.constData();
                    const double *intSrc = intensityValues.constData();
                    for (int idx = 0; idx < mzCount; ++idx) {
                        dstPts[idx] = ScanPoint(mzSrc[idx], static_cast<float>(intSrc[idx]));
                    }
                } else {
                    const double *mzSrc = mzValues.constData();
                    const double *intSrc = intensityValues.constData();
                    for (int idx = 0; idx < mzCount; ++idx) {
                        dstPts[idx] = ScanPoint(static_cast<float>(mzSrc[idx]), static_cast<float>(intSrc[idx]));
                    }
                }

                filterZeroIntensityQPoints(&scanPointsLocal);
                msScanInfosVsScanPoints.push_back({msScanInfoLocal, std::move(scanPointsLocal)});

                msScanInfoLocal = MsScanInfo();
                scanPointsLocal = ScanPoints();
            }
        }

#ifdef __linux__
        evictInteriorUpTo(chunk.end);
#endif
        return {e, msScanInfosVsScanPoints};
    }

}//NAMESPACE
Err MsReaderMzMLMapped::PrivateData::openFile(const QString &filename) {

    ERR_INIT

    QFile file(filename);
    if (!file.open(QIODevice::ReadOnly)) {
        qCritical() << "Error opening file:" << file.errorString();
        ERR_RETURN
    }

    const QFileInfo fileInfo(file);
    const qint64 fileSize = fileInfo.size();
    uchar* ucharData = file.map(0, fileSize);
    if (!ucharData) {
        qCritical() << "Error mapping file:" << file.errorString();
        ERR_RETURN
    }

#ifdef __linux__
    posix_madvise(ucharData, static_cast<size_t>(fileSize), POSIX_MADV_SEQUENTIAL);
#endif

    const QVector<FileChunk> chunks = buildFileChunks(fileSize, ucharData);

#define RUN_PARALLEL
#ifdef RUN_PARALLEL
    const int numChunks = chunks.size();
    std::vector<Err> chunkErrs(static_cast<size_t>(numChunks), eNoError);
    std::vector<QVector<QPair<MsScanInfo, ScanPoints>>> chunkResults(static_cast<size_t>(numChunks));
    std::atomic<int> nextChunk{0};

    const int maxWorkers = qBound(1, ParallelUtils::globalThreadPoolThreadCount(), std::max(1, numChunks));
    QVector<QFuture<void>> workers;
    workers.reserve(maxWorkers);
    for (int w = 0; w < maxWorkers; ++w) {
        workers.push_back(QtConcurrent::run([&]() {
            while (true) {
                const int idx = nextChunk.fetch_add(1, std::memory_order_relaxed);
                if (idx >= numChunks) {
                    break;
                }
                auto res = processChunk(chunks.at(idx));
                chunkErrs[static_cast<size_t>(idx)] = res.first;
                chunkResults[static_cast<size_t>(idx)] = std::move(res.second);
            }
        }));
    }
    for (auto &wf : workers) {
        wf.waitForFinished();
    }

    ScanNumber maxInsertedScan = m_msScanInfo->isEmpty() ? -1 : m_msScanInfo->lastKey();
    for (int idx = 0; idx < numChunks; ++idx) {
        e = chunkErrs[static_cast<size_t>(idx)]; ree;
        auto &vec = chunkResults[static_cast<size_t>(idx)];
        for (QPair<MsScanInfo, ScanPoints> &pr : vec) {
            const MsScanInfo &msScanInfo = pr.first;
            if (msScanInfo.scanNumber < 0) {
                continue;
            }
            if (msScanInfo.scanNumber > maxInsertedScan) {
                m_msScanInfo->insert(m_msScanInfo->end(), msScanInfo.scanNumber, msScanInfo);
                m_scanPoints->insert(m_scanPoints->end(), msScanInfo.scanNumber, std::move(pr.second));
                maxInsertedScan = msScanInfo.scanNumber;
            } else if (!m_msScanInfo->contains(msScanInfo.scanNumber)) {
                m_msScanInfo->insert(msScanInfo.scanNumber, msScanInfo);
                m_scanPoints->insert(msScanInfo.scanNumber, std::move(pr.second));
            }
        }
        QVector<QPair<MsScanInfo, ScanPoints>>().swap(vec);
    }
    qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed()) << "Scan Count" << m_msScanInfo->size();
#else

    for (const FileChunk &fc : chunks) {
        QPair<Err, QVector<QPair<MsScanInfo, ScanPoints>>> result = processChunk(fc);
        e = result.first; ree;
        for (const QPair<MsScanInfo, ScanPoints> &pr : result.second) {
            const MsScanInfo &msScanInfo = pr.first;
            const ScanPoints &scanPoints = pr.second;
            if (m_msScanInfo->contains(msScanInfo.scanNumber) || msScanInfo.scanNumber < 0) {
                continue;
            }
            m_msScanInfo->insert(msScanInfo.scanNumber, msScanInfo);
            m_scanPoints->insert(msScanInfo.scanNumber, scanPoints);
        }
    }

#endif

    file.unmap(ucharData);
    file.close();

    ERR_RETURN
}

Err MsReaderMzMLMapped::PrivateData::closeFile() {

    ERR_INIT

    m_msScanInfo->clear();
    m_scanPoints->clear();

    ERR_RETURN
}

bool MsReaderMzMLMapped::PrivateData::isScanNumberValid(int scanNumber) const {
    return scanNumber >= 1 && scanNumber <= m_msScanInfo->size();
}

///////////////////////////////////////////////////////////////////////////////////////////
//END PRIVATE
///////////////////////////////////////////////////////////////////////////////////////////

MsReaderMzMLMapped::MsReaderMzMLMapped() {
    m_d.reset(new PrivateData(
            &this->m_msScanInfo,
            &this->m_scanPoints)
            );
}

MsReaderMzMLMapped::~MsReaderMzMLMapped() {
}

Err MsReaderMzMLMapped::openFile(const QString &filePath) {

    ERR_INIT

    e = ErrorUtils::isNotEmpty(filePath); ree;
    m_filePath = filePath;

    QFileInfo fi(filePath);
    const QString fileSuffix = fi.suffix();

    e = ErrorUtils::isTrue(
            MzMLNamespace::MZML_SUFFIX == fileSuffix,
            eFileIncorrectTypeError
    ); ree;

    e = m_d->openFile(filePath); ree;

    e = printFileInfo(); ree;
    ERR_RETURN
}

Err MsReaderMzMLMapped::closeFile() {
    return m_d->closeFile();
}

MsReaderBase MsReaderMzMLMapped::msReaderBase() {

    MsReaderBase msReaderBase;
    // NOTE: it is important to set scanInfos first or setScanPoints will Err out.
    msReaderBase.setMsScanInfo(*m_d->m_msScanInfo);
    msReaderBase.setScanPoints(*m_d->m_scanPoints);

    return msReaderBase;
}
