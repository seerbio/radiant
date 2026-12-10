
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
#include <iostream>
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

    bool decompress(const QByteArray &input, QByteArray *output) {

        Q_ASSERT(output);

        const size_t gzipWindowsBits = 15;
        const uInt gzipChunkSize = 32 * 1024;

        output->clear();

        if (input.isEmpty()) {
            return false;
        }

        z_stream strm;
        strm.zalloc = Z_NULL;
        strm.zfree = Z_NULL;
        strm.opaque = Z_NULL;
        strm.avail_in = 0;
        strm.next_in = Z_NULL;

        if (Z_OK != inflateInit2(&strm, gzipWindowsBits)) {
            return false;
        }

        const char *inputData = input.data();
        uInt inputDataLeft = input.length();

        int ret = Z_OK;

        do {

            const uInt chunkSize = std::min(gzipChunkSize, inputDataLeft);

            if (chunkSize <= 0) {
                break;
            }

            strm.next_in = reinterpret_cast<z_const Bytef *>(const_cast<char *>(inputData));
            strm.avail_in = chunkSize;

            inputData += chunkSize;
            inputDataLeft -= chunkSize;

            do {

                char out[gzipChunkSize];

                strm.next_out = reinterpret_cast<Bytef *>(out);
                strm.avail_out = gzipChunkSize;

                ret = inflate(&strm, Z_NO_FLUSH);

                switch (ret) {
                    case Z_NEED_DICT:
                        ret = Z_DATA_ERROR;
                    case Z_DATA_ERROR:
                    case Z_MEM_ERROR:
                    case Z_STREAM_ERROR:
                        inflateEnd(&strm);
                        return false;
                }

                const int have = (gzipChunkSize - strm.avail_out);

                if (have > 0) {
                    output->append(out, have);
                }
            } while (strm.avail_out == 0);
        } while (ret != Z_STREAM_END);

        inflateEnd(&strm);

        return ret == Z_STREAM_END;
    }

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

        QString str;
        str.reserve(65536);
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
        for (size_t i = chunk.start; i < chunk.end; ++i) {

            str += chunk.data[i];

            if (chunk.data[i] == '\n') {
#ifdef __linux__
                if (i >= evictedUpTo + kEvictStride) {
                    evictInteriorUpTo(i);
                }
#endif

                str = str.trimmed();
                if (str.isEmpty() || str.front() != '<') {
                    str.clear();
                    continue;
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

                    str = str.replace(binaryElementName, "");
                    str = str.replace(binaryElementEndName, "");
                    const std::string elementText = str.toStdString();

                    QByteArray binaryData = QByteArray::fromBase64(QByteArray::fromStdString(elementText));

                    QByteArray binaryDataOut;
                    if (compression == COMPRESSION::ZLIB) {
                        decompress(binaryData, &binaryDataOut);
                    }
                    else if (compression == COMPRESSION::NO_COMPRESS){
                        binaryDataOut = binaryData;
                    }

                    if (type == TYPES::FLOAT64) {
                        QVector<double> decodedBLOB = SqlUtils::decodeBLOB<double>(binaryDataOut);
                        if (spectrumType == SPECTRUM_TYPE::MZ_ARR) {
                            mzValues = std::move(decodedBLOB);
                            mzIsFloat = false;
                        } else if (spectrumType == SPECTRUM_TYPE::INTENSITY_ARR) {
                            intensityValues = std::move(decodedBLOB);
                            intensityIsFloat = false;
                        }
                    }
                    else if (type == TYPES::FLOAT32) {
                        QVector<float> decodedBLOBFloat = SqlUtils::decodeBLOB<float>(binaryDataOut);
                        if (spectrumType == SPECTRUM_TYPE::MZ_ARR) {
                            mzValuesFloat = std::move(decodedBLOBFloat);
                            mzIsFloat = true;
                        } else if (spectrumType == SPECTRUM_TYPE::INTENSITY_ARR) {
                            intensityValuesFloat = std::move(decodedBLOBFloat);
                            intensityIsFloat = true;
                        }
                    }
                }
                else if (str.contains(spectrumElementEndName)) {

                    const int mzCount = mzIsFloat ? mzValuesFloat.size() : mzValues.size();
                    const int intCount = intensityIsFloat ? intensityValuesFloat.size() : intensityValues.size();
                    if (mzCount != intCount || msScanInfoLocal.scanNumber < 0) {
                        msScanInfoLocal = MsScanInfo();
                        scanPointsLocal = ScanPoints();
                        str.clear();
                        continue;
                    }

                    e = ErrorUtils::isEqual(mzCount, intCount); rree;

                    scanPointsLocal.resize(mzCount);
                    if (mzIsFloat && intensityIsFloat) {
                        for (int idx = 0; idx < mzCount; ++idx) {
                            scanPointsLocal[idx] = ScanPoint(mzValuesFloat.at(idx), intensityValuesFloat.at(idx));
                        }
                    } else {
                        for (int idx = 0; idx < mzCount; ++idx) {
                            const float mzVal = mzIsFloat ? mzValuesFloat.at(idx) : static_cast<float>(mzValues.at(idx));
                            const float intVal = intensityIsFloat ? intensityValuesFloat.at(idx) : static_cast<float>(intensityValues.at(idx));
                            scanPointsLocal[idx] = ScanPoint(mzVal, intVal);
                        }
                    }

                    filterZeroIntensityQPoints(&scanPointsLocal);
                    msScanInfosVsScanPoints.push_back({msScanInfoLocal, std::move(scanPointsLocal)});

                    msScanInfoLocal = MsScanInfo();
                    scanPointsLocal = ScanPoints();
                }

                str.clear();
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
    const int waveSize = std::max(1, ParallelUtils::globalThreadPoolThreadCount());
    for (int waveStart = 0; waveStart < chunks.size(); waveStart += waveSize) {
        const int waveEnd = std::min(chunks.size(), waveStart + waveSize);
        QVector<FileChunk> waveChunks;
        waveChunks.reserve(waveEnd - waveStart);
        for (int idx = waveStart; idx < waveEnd; ++idx) {
            waveChunks.push_back(chunks.at(idx));
        }

        QFuture<QPair<Err, QVector<QPair<MsScanInfo, ScanPoints>>>> future = QtConcurrent::mapped(waveChunks, processChunk);
        future.waitForFinished();

        for (int idx = 0; idx < waveChunks.size(); ++idx) {
            QPair<Err, QVector<QPair<MsScanInfo, ScanPoints>>> result = future.resultAt(idx);
            e = result.first; ree;
            for (QPair<MsScanInfo, ScanPoints> &pr : result.second) {
                const MsScanInfo &msScanInfo = pr.first;
                if (m_msScanInfo->contains(msScanInfo.scanNumber) || msScanInfo.scanNumber < 0) {
                    continue;
                }

                m_msScanInfo->insert(msScanInfo.scanNumber, msScanInfo);
                m_scanPoints->insert(msScanInfo.scanNumber, std::move(pr.second));
            }
        }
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
