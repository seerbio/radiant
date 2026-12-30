#include "PythiaDIAFFWorkflow.h"

#include "Error.h"
#include "../../AlgorithmsFFLib/tests/FragmentCompetitionTestData.h"
#include "MsReaderParquet.h"
#include "PythiaParameterReader.h"
#include "TargetDecoyCandidatePairManager.h"

#include <QtTest>

class PythiaDIAFFWorkflowTests : public QObject
{
    Q_OBJECT

public:

    PythiaDIAFFWorkflowTests() = default;
    ~PythiaDIAFFWorkflowTests() override = default;

private slots:

    void initTest();

    void buildUniqueInfoScanKeyVsTargetDecoyCandidatePointersTest();

    void competitionToggle_data();
    void competitionToggle();
    void preNnCosineSimGateBoundary();


};

void PythiaDIAFFWorkflowTests::initTest() {
    ERR_INIT

    const QString &testFragLibFilePath
            = QDir(qApp->applicationDirPath()).filePath("FragLibReaderTests.fragLibFF");

    const QString &testFastaFilePath
            = QDir(qApp->applicationDirPath()).filePath("human_plasma_entrapment_super_trunc.fasta");

    PythiaDIAFFWorkflow pythiaDiaffWorkflow;
    e = pythiaDiaffWorkflow.init(
            PythiaParameterReader::genericPythiaParametersForTests(),
            testFragLibFilePath,
            testFastaFilePath,
            ""
            );
    QCOMPARE(e, eNoError);

    e = pythiaDiaffWorkflow.init(
            PythiaParameterReader::genericPythiaParametersForTests(),
            "kalliope.fragLibDF",
            testFastaFilePath,
            ""
    );
    QCOMPARE(e, eFileError);

    e = pythiaDiaffWorkflow.init(
            PythiaParameterReader::genericPythiaParametersForTests(),
            testFragLibFilePath,
            "bellatrix.fasta",
            ""
    );
    QCOMPARE(e, eFileError);

}

void PythiaDIAFFWorkflowTests::buildUniqueInfoScanKeyVsTargetDecoyCandidatePointersTest() {

    ERR_INIT

    const QString &testFragLibFilePath
            = QDir(qApp->applicationDirPath()).filePath("FragLibReaderTests.fragLibFF");

    const QString &testFastaFilePath
            = QDir(qApp->applicationDirPath()).filePath("human_plasma_entrapment_super_trunc.fasta");

    const QString &testMsFilePath
            = QDir(qApp->applicationDirPath()).filePath("EXP22092_2022ms0742X32_A.raw.mzML.trunc.prqFF");

    MsReaderParquet msReaderParquet;
    e = msReaderParquet.openFile(testMsFilePath);
    QCOMPARE(e, eNoError);

    const QVector<MsScanInfo> uniqueMsScanInfos = msReaderParquet.getUniqueTandemMsScanInfos();

    PythiaDIAFFWorkflow pythiaDiaffWorkflow;
    e = pythiaDiaffWorkflow.init(
            PythiaParameterReader::genericPythiaParametersForTests(),
            testFragLibFilePath,
            testFastaFilePath,
            ""
            );
    QCOMPARE(e, eNoError);

}


void PythiaDIAFFWorkflowTests::competitionToggle_data() {
    QTest::addColumn<bool>("enabled");
    QTest::newRow("enabled") << true;
    QTest::newRow("disabled") << false;
}

void PythiaDIAFFWorkflowTests::competitionToggle() {
    QFETCH(bool, enabled);
    CompetitionCandidateFixture weak;
    CompetitionCandidateFixture strong("PEPTIDER", {300, 400, 500, 600, 800});
    weak.scores.integrations[4] = 0;
    PythiaDIAFFWorkflow workflow;
    workflow.m_pythiaParameters.competitionEnabled = enabled;
    QVector<CandidateScores*> rows = {&weak.scores, &strong.scores};
    QCOMPARE(workflow.applyFragmentCompetition(&rows), eNoError);
    QCOMPARE(rows.size(), enabled ? 1 : 2);
    QCOMPARE(rows.contains(&weak.scores), !enabled);
    QVERIFY(rows.contains(&strong.scores));
}

void PythiaDIAFFWorkflowTests::preNnCosineSimGateBoundary() {
    CompetitionCandidateFixture below("PEPTIDEK", {300, 400, 500, 600, 700});
    CompetitionCandidateFixture exact("PEPTIDER", {300, 400, 500, 600, 800});
    CompetitionCandidateFixture above("PEPTIDEA", {300, 400, 500, 600, 900});
    CompetitionCandidateFixture decoy("PEPTIDEV", {300, 400, 500, 600, 950});
    decoy.scores.isDecoy = true;

    below.scores.featuresArray[CosineSimSum100] = 1.99f;
    exact.scores.featuresArray[CosineSimSum100] = 2.00f;
    above.scores.featuresArray[CosineSimSum100] = 2.01f;
    decoy.scores.featuresArray[CosineSimSum100] = 2.00f;

    below.scores.discriminantScore = 5.0;
    exact.scores.discriminantScore = 4.0;
    above.scores.discriminantScore = 3.0;
    decoy.scores.discriminantScore = 1.0;

    QVector<CandidateScores*> rows = {&below.scores, &exact.scores, &above.scores, &decoy.scores};
    QCOMPARE(PythiaDIAFFWorkflow::filterScoredCandidatesForNeuralNet(4, 100, false, &rows), eNoError);
    QVERIFY(!rows.contains(&below.scores));
    QVERIFY(rows.contains(&exact.scores));
    QVERIFY(rows.contains(&above.scores));
    QVERIFY(rows.contains(&decoy.scores));
}

QTEST_MAIN(PythiaDIAFFWorkflowTests)

#include "PythiaDIAFFWorkflowTests.moc"
