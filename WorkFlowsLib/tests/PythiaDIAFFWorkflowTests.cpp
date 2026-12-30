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
    void symmetricNnFdrTrainingPoolRetainsTiedCutoffGroup();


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

void PythiaDIAFFWorkflowTests::symmetricNnFdrTrainingPoolRetainsTiedCutoffGroup() {
    CompetitionCandidateFixture t1("PEPTIDEK", {300, 400, 500, 600, 700});
    CompetitionCandidateFixture t2("PEPTIDER", {300, 400, 500, 600, 800});
    CompetitionCandidateFixture t3("PEPTIDEA", {300, 400, 500, 600, 900});
    CompetitionCandidateFixture dTie("PEPTIDEV", {300, 400, 500, 600, 950});
    CompetitionCandidateFixture tLow("PEPTIDEL", {300, 400, 500, 600, 980});
    CompetitionCandidateFixture dLow("PEPTIDEI", {300, 400, 500, 600, 990});
    dTie.scores.isDecoy = true;
    dLow.scores.isDecoy = true;

    for (auto *cs : {&t1.scores, &t2.scores, &t3.scores, &dTie.scores, &tLow.scores, &dLow.scores}) {
        cs->featuresArray[CosineSimSum100] = 5.0f;
    }

    // t1, t2, t3 pass < 50% FDR (1 decoy / 3 targets = 33.3% FDR at score 5.0).
    // dTie is tied with t3 at score 5.0; tLow/dLow sit below cutoff (2 decoys / 4 targets = 50% FDR).
    t1.scores.discriminantScore = 10.0;
    t2.scores.discriminantScore = 8.0;
    t3.scores.discriminantScore = 5.0;
    dTie.scores.discriminantScore = 5.0;
    tLow.scores.discriminantScore = 1.0;
    dLow.scores.discriminantScore = 2.0;

    QVector<CandidateScores*> rows = {
        &t1.scores, &t2.scores, &t3.scores, &dTie.scores, &tLow.scores, &dLow.scores
    };
    QCOMPARE(PythiaDIAFFWorkflow::filterScoredCandidatesForNeuralNet(4, 1, false, &rows), eNoError);
    QVERIFY(rows.contains(&t1.scores));
    QVERIFY(rows.contains(&t2.scores));
    QVERIFY(rows.contains(&t3.scores));
    QVERIFY(rows.contains(&dTie.scores));
    QVERIFY(!rows.contains(&tLow.scores));
    QVERIFY(!rows.contains(&dLow.scores));
}

QTEST_MAIN(PythiaDIAFFWorkflowTests)

#include "PythiaDIAFFWorkflowTests.moc"
