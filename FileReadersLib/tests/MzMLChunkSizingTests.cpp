#include "MzMLChunkSizing.h"
#include "MsReaderMzMLMapped.h"
#include "MsReaderMzMLLazyLoad.h"

#include <QtTest>
#include <QDir>
#include <QFileInfo>
#include <QRegularExpression>
#include <QTemporaryFile>

class MzMLChunkSizingTests : public QObject {
    Q_OBJECT
private slots:
    void fileSizeCap();
    void supportedBoundaryPrefix();
    void unavailableRanges();
    void readerResults();
};

void MzMLChunkSizingTests::unavailableRanges() {
    MsReaderBase reader;
    QMap<ScanNumber, MsScanInfo> infos;
    for (int scan = 1; scan <= 3; ++scan) {
        MsScanInfo info;
        info.scanNumber = scan;
        info.msLevel = scan == 1 ? 1 : 2;
        info.scanTime = scan;
        infos.insert(scan, info);
    }
    reader.setMsScanInfo(infos);
    const auto expectUnavailable = []() {
        QTest::ignoreMessage(QtDebugMsg, QRegularExpression(".*MS1 Scan Range unavailable.*"));
        QTest::ignoreMessage(QtDebugMsg, QRegularExpression(".*MS2 Scan Range unavailable.*"));
    };
    expectUnavailable();
    QCOMPARE(reader.printFileInfo(), Error::eNoError);
    QVERIFY(reader.mzMs2Min() > reader.mzMs2Max());

    QMap<ScanNumber, ScanPoints> points;
    points.insert(1, {{1000.0f, 1.0f}, {1100.0f, 1.0f}});
    points.insert(2, {{10.0f, 1.0f}, {20.0f, 1.0f}});
    points.insert(3, {{30.0f, 1.0f}, {40.0f, 1.0f}});
    QCOMPARE(reader.setScanPoints(points), Error::eNoError);
    QCOMPARE(reader.printFileInfo(), Error::eNoError);
    QCOMPARE(reader.mzMs2Min(), 10.0f);
    QCOMPARE(reader.mzMs2Max(), 40.0f);

    for (auto &scanPoints : points) scanPoints.clear();
    QCOMPARE(reader.setScanPoints(points), Error::eNoError);
    expectUnavailable();
    QCOMPARE(reader.printFileInfo(), Error::eNoError);
    QVERIFY(reader.mzMs2Min() > reader.mzMs2Max());
}

void MzMLChunkSizingTests::supportedBoundaryPrefix() {
    struct RestorePool {
        int previous = QThreadPool::globalInstance()->maxThreadCount();
        ~RestorePool() { QThreadPool::globalInstance()->setMaxThreadCount(previous); }
    } restore;
    QThreadPool::globalInstance()->setMaxThreadCount(2);
    QByteArray xml(4 * MzMLChunkSizing::minimumChunkBytes, 'x');
    const int midpoint = xml.size() / 2;
    const QByteArray unsupported = "<spectrum\tindex=\"0\">\n<spectrum\nindex=\"1\">\n<spectrumList>\n";
    xml.replace(midpoint, unsupported.size(), unsupported);
    const int supportedStart = midpoint + unsupported.size();
    const QByteArray supported = "<spectrum index=\"2\">";
    xml.replace(supportedStart, supported.size(), supported);
    const auto ranges = MzMLChunkSizing::ranges(xml.constData(), xml.size());
    QCOMPARE(ranges.size(), 2);
    QCOMPARE(ranges[0].second, size_t(supportedStart));
    QCOMPARE(ranges[1].first, size_t(supportedStart));
    QCOMPARE(ranges[1].second, size_t(xml.size()));
}

void MzMLChunkSizingTests::fileSizeCap() {
    struct RestorePool {
        int previous = QThreadPool::globalInstance()->maxThreadCount();
        ~RestorePool() { QThreadPool::globalInstance()->setMaxThreadCount(previous); }
    } restore;
    QThreadPool::globalInstance()->setMaxThreadCount(7);
    QCOMPARE(MzMLChunkSizing::chunkCount(1), 1);
    QCOMPARE(MzMLChunkSizing::chunkCount(MzMLChunkSizing::minimumChunkBytes - 1), 1);
    QCOMPARE(MzMLChunkSizing::chunkCount(3 * MzMLChunkSizing::minimumChunkBytes), 3);
    QCOMPARE(MzMLChunkSizing::chunkCount(100 * MzMLChunkSizing::minimumChunkBytes), 7);
}

void MzMLChunkSizingTests::readerResults() {
    struct RestorePool {
        int previous = QThreadPool::globalInstance()->maxThreadCount();
        ~RestorePool() { QThreadPool::globalInstance()->setMaxThreadCount(previous); }
    } restore;
    // Indexed, uncompressed spectra larger than the historical 500 KB overlap.
    QTemporaryFile synthetic(QDir::tempPath() + "/chunk-sizing-XXXXXX.mzML");
    QVERIFY(synthetic.open());
    QByteArray xml("<mzML>\n<spectrumList>\n");
    QVector<qint64> offsets;
    for (int scan = 1; scan <= 7; ++scan) {
        offsets.push_back(xml.size());
        xml += "<spectrum index=\"" + QByteArray::number(scan - 1) + "\" id=\"scan=" + QByteArray::number(scan) + "\">\n";
        xml += "<cvParam accession=\"MS:1000511\" value=\"1\"/>\n";
        xml += "<cvParam accession=\"MS:1000016\" value=\"" + QByteArray::number(scan) + "\" unitName=\"second\"/>\n";
        for (const char *kind : {"MS:1000514", "MS:1000515"}) {
            const QVector<double> values(50000, kind[9] == '4' ? 100.0 + scan : 200.0 + scan);
            const QByteArray bytes(reinterpret_cast<const char *>(values.constData()), values.size() * sizeof(double));
            xml += "<binaryDataArray>\n<cvParam accession=\"MS:1000523\"/>\n<cvParam accession=\"MS:1000576\"/>\n";
            xml += "<cvParam accession=\"" + QByteArray(kind) + "\"/>\n<binary>" + bytes.toBase64() + "</binary>\n</binaryDataArray>\n";
        }
        xml += "</spectrum>\n";
    }
    xml += "</spectrumList>\n<indexList>\n<index name=\"spectrum\">\n";
    for (int i = 0; i < offsets.size(); ++i)
        xml += "<offset idRef=\"scan=" + QByteArray::number(i + 1) + "\">" + QByteArray::number(offsets[i]) + "</offset>\n";
    xml += "</index>\n</indexList>\n</mzML>\n";
    QCOMPARE(synthetic.write(xml), qint64(xml.size()));
    synthetic.flush();
    const QString fixture = QDir(qApp->applicationDirPath()).filePath("1min.mzML");
    for (const QString &file : {fixture, synthetic.fileName()}) {
        QVERIFY(QFileInfo::exists(file));
        QThreadPool::globalInstance()->setMaxThreadCount(1);
        MsReaderMzMLMapped baseline;
        QCOMPARE(baseline.openFile(file), Error::eNoError);
        const auto expectedInfo = baseline.getMsScanInfos();
        const auto expectedPoints = baseline.getScanPoints();
        QVERIFY(!expectedInfo.isEmpty());
        if (file == synthetic.fileName()) QCOMPARE(expectedInfo.size(), 7);
        QMap<ScanNumber, MsScanInfo> expectedLazyInfo;
        for (int workers : {1, 2, 3, 7, 64}) {
            QThreadPool::globalInstance()->setMaxThreadCount(workers);
            if (file == synthetic.fileName()) {
                const auto ranges = MzMLChunkSizing::ranges(xml.constData(), xml.size());
                QVERIFY(ranges.size() <= workers);
                size_t position = 0;
                for (const auto &range : ranges) {
                    QCOMPARE(range.first, position);
                    QVERIFY(range.second > range.first);
                    if (range.first != 0)
                        QVERIFY(xml.mid(range.first, 10).startsWith("<spectrum "));
                    position = range.second;
                }
                QCOMPARE(position, size_t(xml.size()));
                QThreadPool::globalInstance()->setMaxThreadCount(workers + 1);
                QThreadPool::globalInstance()->setMaxThreadCount(workers);
                QCOMPARE(MzMLChunkSizing::ranges(xml.constData(), xml.size()), ranges);
            }
            MsReaderMzMLMapped mapped;
            MsReaderMzMLLazyLoad lazy;
            QCOMPARE(mapped.openFile(file), Error::eNoError);
            QCOMPARE(lazy.openFile(file), Error::eNoError);
            QCOMPARE(mapped.getScanPoints(), expectedPoints);
            QCOMPARE(mapped.getMsScanInfos().keys(), expectedInfo.keys());
            auto lazyInfo = lazy.getMsScanInfos();
            if (workers == 1) expectedLazyInfo = lazyInfo;
            QCOMPARE(lazyInfo.keys(), expectedInfo.keys());
            QVector<MsScanInfo *> pointers;
            for (auto it = lazyInfo.begin(); it != lazyInfo.end(); ++it) {
                QCOMPARE(it->scanTime, expectedInfo[it.key()].scanTime);
                QCOMPARE(it->msLevel, expectedInfo[it.key()].msLevel);
                const auto mappedInfo = mapped.getMsScanInfos().value(it.key());
                QCOMPARE(mappedInfo.scanTime, it->scanTime);
                QCOMPARE(mappedInfo.msLevel, it->msLevel);
                QCOMPARE(it->scanOffsetStart, expectedLazyInfo[it.key()].scanOffsetStart);
                QCOMPARE(it->scanOffsetEnd, expectedLazyInfo[it.key()].scanOffsetEnd);
                QVERIFY(it->scanOffsetStart >= 0);
                QVERIFY(it->scanOffsetEnd > it->scanOffsetStart);
                pointers.push_back(&it.value());
            }
            QMap<ScanNumber, ScanPoints> lazyPoints;
            QCOMPARE(lazy.extractScanPoints(pointers, &lazyPoints), Error::eNoError);
            QCOMPARE(lazyPoints, expectedPoints);
        }
    }
}

QTEST_GUILESS_MAIN(MzMLChunkSizingTests)
#include "MzMLChunkSizingTests.moc"
