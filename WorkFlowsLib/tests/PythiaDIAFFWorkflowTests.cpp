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
    void postNnDisabledDeduplicationRetainsCloserWindowAndRecomputesFdr();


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

void PythiaDIAFFWorkflowTests::postNnDisabledDeduplicationRetainsCloserWindowAndRecomputesFdr() {
    // Target duplicate across two overlapping windows: closer window must be retained.
    CompetitionCandidateFixture targetFar("PEPTIDEK", {300, 400, 500, 600, 700});
    targetFar.scores.targetKey = "win_500_510";
    targetFar.scores.classifierScore = 0.002;
    targetFar.scores.discriminantScore = 50.0;
    targetFar.scores.featuresArray[TargetWindowLocation] = 0.45f;

    CandidateScores targetNear = targetFar.scores;
    targetNear.targetKey = "win_505_515";
    targetNear.classifierScore = 0.004;
    targetNear.discriminantScore = 40.0;
    targetNear.featuresArray[TargetWindowLocation] = 0.05f;

    // Second target tied within ROUNDING_PRECISION_DECIMAL with higher discriminantScore
    // to verify two-stage strict sort orders tSame blocks by descending discriminantScore.
    CompetitionCandidateFixture targetTied("PEPTIDER", {300, 400, 500, 600, 800});
    targetTied.scores.targetKey = "win_505_515";
    targetTied.scores.classifierScore = 0.004 + 1e-12;
    targetTied.scores.discriminantScore = 90.0;

    // Reverse decoy duplicate across two windows.
    CompetitionCandidateFixture decoyFar("PEPTIDEA", {300, 400, 500, 600, 900});
    decoyFar.scores.isDecoy = true;
    decoyFar.scores.targetKey = "win_500_510";
    decoyFar.scores.classifierScore = 0.008;
    decoyFar.scores.discriminantScore = 10.0;
    decoyFar.scores.featuresArray[TargetWindowLocation] = 0.40f;

    CandidateScores decoyNear = decoyFar.scores;
    decoyNear.targetKey = "win_505_515";
    decoyNear.classifierScore = 0.009;
    decoyNear.discriminantScore = 8.0;
    decoyNear.featuresArray[TargetWindowLocation] = 0.05f;

    QVector<CandidateScores*> rows = {
        &targetFar.scores, &targetNear, &targetTied.scores, &decoyFar.scores, &decoyNear
    };
    PythiaDIAFFWorkflow::deduplicateOverlappingWindowCandidates(&rows);

    // 5 -> 3 rows: targetNear, targetTied (ordered first in tSame block by discriminantScore), decoyNear.
    QCOMPARE(rows.size(), 3);
    QCOMPARE(rows.at(0), &targetTied.scores);
    QCOMPARE(rows.at(1), &targetNear);
    QCOMPARE(rows.at(2), &decoyNear);

    // Recomputed tied +1 q-values and decoyRatios on deduplicated (2 targets, 1 decoy) population:
    // Block 0 (2 targets, 0 decoys): q = (0+1)/2 = 0.5, decoyRatio = 0/2 = 0.0
    // Block 1 (2 targets, 1 decoy):  q = min(1.0, (1+1)/2) = 1.0, decoyRatio = 1/2 = 0.5
    QVERIFY(std::is_sorted(
        rows.begin(), rows.end(), &PythiaDIAFFWorkflow::classifierScoreBucketLess));
    QVERIFY(std::abs(targetTied.scores.qValue - 0.5) < 1e-9);
    QVERIFY(std::abs(targetNear.qValue - 0.5) < 1e-9);
    QVERIFY(std::abs(targetTied.scores.decoyRatio - 0.0) < 1e-9);
    QVERIFY(std::abs(targetNear.decoyRatio - 0.0) < 1e-9);
    QVERIFY(std::abs(decoyNear.qValue - 1.0) < 1e-9);
    QVERIFY(std::abs(decoyNear.decoyRatio - 0.5) < 1e-9);

    // Non-transitive tSame chain (0, 0.75*tol, 1.5*tol) must remain strictly ordered under
    // the shared bucketed comparator.
    const double tol = static_cast<double>(S_GLOBAL_SETTINGS.ROUNDING_PRECISION_DECIMAL);
    CompetitionCandidateFixture chainA("PEPTIDEG", {300, 400, 500, 600, 710});
    chainA.scores.targetKey = "win_505_515";
    chainA.scores.classifierScore = 0.0;
    chainA.scores.discriminantScore = 10.0;
    CandidateScores chainADup = chainA.scores;
    chainADup.targetKey = "win_500_510";
    chainADup.featuresArray[TargetWindowLocation] = 0.45f;

    CompetitionCandidateFixture chainB("PEPTIDEH", {300, 400, 500, 600, 720});
    chainB.scores.targetKey = "win_505_515";
    chainB.scores.classifierScore = 0.75 * tol;
    chainB.scores.discriminantScore = 1.0;

    CompetitionCandidateFixture chainC("PEPTIDEI", {300, 400, 500, 600, 730});
    chainC.scores.targetKey = "win_505_515";
    chainC.scores.classifierScore = 1.5 * tol;
    chainC.scores.discriminantScore = 100.0;

    QVector<CandidateScores*> chainRows = {
        &chainC.scores, &chainADup, &chainB.scores, &chainA.scores
    };
    PythiaDIAFFWorkflow::deduplicateOverlappingWindowCandidates(&chainRows);
    QCOMPARE(chainRows.size(), 3);
    QVERIFY(std::is_sorted(
        chainRows.begin(), chainRows.end(), &PythiaDIAFFWorkflow::classifierScoreBucketLess));
}

QTEST_MAIN(PythiaDIAFFWorkflowTests)

#include "PythiaDIAFFWorkflowTests.moc"
