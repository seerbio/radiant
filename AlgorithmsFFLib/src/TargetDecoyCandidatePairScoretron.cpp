//
// Created by anichols on 10/18/23.
//

#include "TargetDecoyCandidatePairScoretron.h"

#include "CandidateScores.h"
#include "CandidateScorertron.h"
#include "CentroidMs2IonMobilityIndex.h"
#include "IsotopicDistributionBuilder.h"
#include "MsCalibratomatic.h"
#include "Ms2IonMobilityIndexBase.h"
#include "ParallelUtils.h"
#include "XICPeakManager.h"

#include <QtConcurrent/QtConcurrent>
#include <QMutex>
#include <QSharedPointer>
#include <QWaitCondition>

#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>

class TargetDecoyPairParallelInput;

struct TargetKeyScoringContext {
    QMap<ScanNumber, ScanPoints> ownedScanPoints;
    QSharedPointer<MsFrame> ownedMsFrameMzTarget;
    QSharedPointer<TurboXIC> ownedTurboXicMS2;
    QSharedPointer<CentroidMs2IonMobilityIndex> ownedMs2IonMobilityIndex;
    MsFrame *msFrameMzTarget = nullptr;
    TurboXIC *turboXicMS2 = nullptr;
    Ms2IonMobilityIndexBase *ms2IonMobilityIndex = nullptr;
};

namespace {

    constexpr int kChunkOversubscription = 4;
    constexpr int kMinChunkSizeRatio = 2;

    void filterMs1ScanPointsByIntensityThreshold(
        float minIntensity,
        QMap<ScanNumber, ScanPoints> *scanNumberVsScanPoints
        ) {

        if (scanNumberVsScanPoints == nullptr || minIntensity <= 0.0f) {
            return;
        }

        for (auto it = scanNumberVsScanPoints->begin(); it != scanNumberVsScanPoints->end(); ++it) {
            ScanPoints &scanPoints = it.value();
            scanPoints.erase(
                std::remove_if(
                    scanPoints.begin(),
                    scanPoints.end(),
                    [minIntensity](const ScanPoint &point) {
                        return point.y() < minIntensity;
                    }
                    ),
                scanPoints.end()
                );
        }
    }

    bool readerHasIonMobility(const MsReaderPointerAcc *msReaderPointerAcc) {
        return msReaderPointerAcc != nullptr
            && !msReaderPointerAcc->ptr.isNull()
            && msReaderPointerAcc->ptr->hasIonMobility();
    }

    struct Ms2IonMobilityIndexStorage {
        CentroidMs2IonMobilityIndex centroidIndex;
        Ms2IonMobilityIndexBase *indexPntr = nullptr;
    };

    Err ensureTargetScanPointsLoaded(
        const TargetDecoyPairParallelInput &pi,
        QMap<ScanNumber, ScanPoints> *scanNumberVsScanPoints
        );

    Err initLocalMs2Frame(
        const TargetDecoyPairParallelInput &pi,
        QMap<ScanNumber, ScanPoints> *scanNumberVsScanPoints,
        MsFrame *msFrameMzTarget
        );

    Err buildCentroidMs2IonMobilityIndex(
        const TargetDecoyPairParallelInput &pi,
        QMap<ScanNumber, ScanPoints> *scanNumberVsScanPoints,
        const MsFrame &msFrameMzTarget,
        Ms2IonMobilityIndexStorage *indexStorage
        );

    Err buildMs2IonMobilityIndex(
        const TargetDecoyPairParallelInput &pi,
        bool needsMs2IonMobilityIndex,
        QMap<ScanNumber, ScanPoints> *scanNumberVsScanPoints,
        const MsFrame *msFrameMzTarget,
        Ms2IonMobilityIndexStorage *indexStorage
        );

    bool containsMs2IonMobilityFeature(const QVector<Features> &features);

    Err buildTargetKeyScoringContext(
        const TargetDecoyPairParallelInput &pi,
        TargetKeyScoringContext *context
        );

    bool cachedTargetKeyContextIsCompatible(
        const MsFrame *msFrameMzTarget,
        const TurboXIC *turboXicMS2,
        const TargetKeyScoringContext *context
        ) {
        if (context == nullptr) {
            return false;
        }

        // If the caller provides concrete frame/XIC bindings, a cached context
        // must reference the same objects. Otherwise we can dereference stale
        // borrowed pointers after those owners are replaced.
        if (msFrameMzTarget != nullptr
            && context->msFrameMzTarget != msFrameMzTarget) {
            return false;
        }
        if (turboXicMS2 != nullptr
            && context->turboXicMS2 != turboXicMS2) {
            return false;
        }
        if (turboXicMS2 == nullptr
            && msFrameMzTarget != nullptr
            && context->ownedTurboXicMS2.isNull()) {
            return false;
        }

        return true;
    }

    QVector<TargetDecoyCandidatePair*> sliceTargetDecoyPointers(
        const QVector<TargetDecoyCandidatePair*> &targetDecoyPointers,
        int sliceIndex,
        int sliceCount
        ) {

        const QPair<int, int> sliceBounds
            = TargetDecoyCandidatePairScoretronUtils::calculateSliceBounds(
                targetDecoyPointers.size(),
                sliceIndex,
                sliceCount
                );
        return targetDecoyPointers.mid(sliceBounds.first, sliceBounds.second);
    }

    QVector<int> emittedChunkSizes(
        const QVector<int> &candidateCounts,
        const QVector<int> &sliceCounts
        ) {
        QVector<int> chunkSizes;
        for (int itemIndex = 0; itemIndex < candidateCounts.size(); ++itemIndex) {
            const int candidateCount = candidateCounts.at(itemIndex);
            const int sliceCount = sliceCounts.value(itemIndex, 1);
            for (int sliceIndex = 0; sliceIndex < sliceCount; ++sliceIndex) {
                const QPair<int, int> sliceBounds
                    = TargetDecoyCandidatePairScoretronUtils::calculateSliceBounds(
                        candidateCount,
                        sliceIndex,
                        sliceCount
                        );
                chunkSizes.push_back(sliceBounds.second);
            }
        }
        return chunkSizes;
    }

    void logAdaptiveChunkingIfVerbose(
        int verbosity,
        const char *label,
        int threadCount,
        const QVector<int> &candidateCounts,
        const QVector<int> &sliceCounts
        ) {
        if (verbosity <= 0 || candidateCounts.isEmpty()) {
            return;
        }

        const int totalCandidates = std::accumulate(
            candidateCounts.begin(),
            candidateCounts.end(),
            0
            );
        const int targetChunkCount = kChunkOversubscription * threadCount;
        const int targetChunkSize
            = TargetDecoyCandidatePairScoretronUtils::calculateTargetChunkSize(
                totalCandidates,
                threadCount
                );
        const int minChunkSize
            = TargetDecoyCandidatePairScoretronUtils::calculateMinChunkSize(targetChunkSize);
        QVector<int> chunkSizes = emittedChunkSizes(candidateCounts, sliceCounts);
        std::sort(chunkSizes.begin(), chunkSizes.end());
        const int emittedChunkCount = chunkSizes.size();
        const int minEmittedChunkSize = chunkSizes.first();
        const int medianEmittedChunkSize = chunkSizes.at(chunkSizes.size() / 2);
        const int maxEmittedChunkSize = chunkSizes.last();

        qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed())
                 << label
                 << "total_candidates=" << totalCandidates
                 << "thread_count=" << threadCount
                 << "target_chunk_count=" << targetChunkCount
                 << "target_chunk_size=" << targetChunkSize
                 << "min_chunk_size=" << minChunkSize
                 << "emitted_chunk_count=" << emittedChunkCount
                 << "min_emitted_chunk_size=" << minEmittedChunkSize
                 << "median_emitted_chunk_size=" << medianEmittedChunkSize
                 << "max_emitted_chunk_size=" << maxEmittedChunkSize;
    }

}

namespace TargetDecoyCandidatePairScoretronUtils {

int calculateTargetChunkSize(int totalCandidatesInBatch, int threadCount) {
    if (totalCandidatesInBatch <= 0 || threadCount <= 0) {
        return 0;
    }

    const int targetChunkCount = kChunkOversubscription * threadCount;
    return static_cast<int>(std::ceil(
        static_cast<double>(totalCandidatesInBatch) / targetChunkCount
        ));
}

int calculateMinChunkSize(int targetChunkSize) {
    if (targetChunkSize <= 0) {
        return 0;
    }

    return static_cast<int>(std::ceil(
        static_cast<double>(targetChunkSize) / kMinChunkSizeRatio
        ));
}

int calculateSliceCount(
    int candidateCount,
    int targetChunkSize,
    int minChunkSize
    ) {
    if (candidateCount <= 0
        || targetChunkSize <= 0
        || minChunkSize <= 0
        || candidateCount <= minChunkSize) {
        return 1;
    }

    int sliceCount = static_cast<int>(std::ceil(
        static_cast<double>(candidateCount) / targetChunkSize
        ));
    sliceCount = std::max(1, sliceCount);

    while (sliceCount > 1) {
        const int smallestChunk = candidateCount / sliceCount;
        if (smallestChunk >= minChunkSize) {
            break;
        }
        --sliceCount;
    }

    return std::max(1, sliceCount);
}

QVector<int> calculateAdaptiveSliceCounts(
    const QVector<int> &candidateCounts,
    int threadCount
    ) {
    QVector<int> sliceCounts;
    sliceCounts.reserve(candidateCounts.size());

    if (candidateCounts.isEmpty()) {
        return sliceCounts;
    }

    const int targetChunkCount = kChunkOversubscription * threadCount;
    const int totalCandidatesInBatch = std::accumulate(
        candidateCounts.begin(),
        candidateCounts.end(),
        0
        );

    const int targetChunkSize = calculateTargetChunkSize(totalCandidatesInBatch, threadCount);
    const int minChunkSize = calculateMinChunkSize(targetChunkSize);

    if (targetChunkCount <= 0 || candidateCounts.size() >= targetChunkCount) {
        sliceCounts.fill(1, candidateCounts.size());
        return sliceCounts;
    }

    for (int candidateCount : candidateCounts) {
        sliceCounts.push_back(calculateSliceCount(
            candidateCount,
            targetChunkSize,
            minChunkSize
            ));
    }

    return sliceCounts;
}

QPair<int, int> calculateSliceBounds(int itemCount, int sliceIndex, int sliceCount) {
    if (itemCount <= 0) {
        return qMakePair(0, 0);
    }

    if (sliceCount <= 1) {
        return qMakePair(0, itemCount);
    }

    const int boundedSliceIndex = std::clamp(sliceIndex, 0, sliceCount - 1);
    const int baseChunkSize = itemCount / sliceCount;
    const int remainder = itemCount % sliceCount;
    const int smallerChunkCount = sliceCount - remainder;
    const int isLargerChunk = boundedSliceIndex >= smallerChunkCount ? 1 : 0;
    const int startIndex = boundedSliceIndex * baseChunkSize
                         + std::max(0, boundedSliceIndex - smallerChunkCount);
    const int chunkSize = baseChunkSize + isLargerChunk;

    return qMakePair(startIndex, chunkSize);
}

}


TargetDecoyCandidatePairScoretron2::TargetDecoyCandidatePairScoretron2()
: m_msReaderPointerAcc(nullptr)
, m_turboXICMS1(nullptr)
, m_msFrameMS1(nullptr)
, m_turboXIC2DMS1(nullptr)
{}

TargetDecoyCandidatePairScoretron2::~TargetDecoyCandidatePairScoretron2() {
    releaseScoringData();
}

void TargetDecoyCandidatePairScoretron2::releaseScoringData() {
    clearTargetKeyScoringContextCache();
    delete m_turboXICMS1;
    m_turboXICMS1 = nullptr;
    delete m_msFrameMS1;
    m_msFrameMS1 = nullptr;
    for (MsFrame *msFrame : m_mzTargetKeyVsMsFramePntr) {
        delete msFrame;
    }
    m_mzTargetKeyVsMsFramePntr.clear();
    m_diaTargetFrames.clear();
    m_ms1ScanNumberVsScanPoints.clear();
    m_scanNumberVsScanTime.clear();
    m_uniqueTandemMsScanInfos.clear();
}

class TargetDecoyPairParallelInput {

public:

    MzTargetKey targetKey;
    MsScanInfo msScanInfo;
    MsCalibratomatic msCalibratomatic;
    QMap<ScanNumber, ScanPoints*> diaTargetFrame;
    QMap<ScanNumber, ScanTime> scanNumberVsScanTime;
    MsFrame *msFrameMzTarget = nullptr;
    QVector<TargetDecoyCandidatePair*> targetDecoyPointers;
    int topNMs2Ions = -1.0;
    PythiaParameters pythiaParameters;
    QPair<double, double> scanTimeMinMax;
    TurboXIC *turboXicMS1 = nullptr;
    TurboXIC *turboXicMS2 = nullptr;
    MsFrame *msFrameMS1 = nullptr;
    float minPeakCount = -1.0;
    QMap<int, QVector<float>> averagineTable;
    QVector<float> weights;
    QVector<Features> features;
    bool useTopNIntegrationsParameter = false;
    bool useAdaptiveIonMobilityCentering = false;
    MsReaderPointerAcc *msReaderPointerAcc = nullptr;
    float ionMobilityToleranceOverride = -1.0f;
    int candidateSliceIndex = 0;
    int candidateSliceCount = 1;
    const TargetKeyScoringContext *targetKeyContext = nullptr;
};


Err TargetDecoyCandidatePairScoretron2::init(
        const PythiaParameters &pythiaParameters,
        MsReaderPointerAcc *msReaderPointerAcc
        ) {

    ERR_INIT

    e = ErrorUtils::isTrue(pythiaParameters.isValid()); ree;
    e = ErrorUtils::isTrue(msReaderPointerAcc->ptr->isInit()); ree;

    releaseScoringData();

    m_msReaderPointerAcc = msReaderPointerAcc;
    m_pythiaParameters = pythiaParameters;

    m_scanNumberVsScanTime = m_msReaderPointerAcc->ptr->getScanNumberVsScanTime();
    m_scanTimeMinMax = m_msReaderPointerAcc->ptr->scanTimeMinMax();
    m_uniqueTandemMsScanInfos = m_msReaderPointerAcc->ptr->getUniqueTandemMsScanInfos();

    QMap<MzTargetKey, QMap<ScanNumber, ScanPoints*>> diaTargetFrames;
    if (!msReaderPointerAcc->useLazyLoading()) {
        e = m_msReaderPointerAcc->ptr->collateMS2MzTargetFrames(&diaTargetFrames); ree;
    }

    const bool canUseDirectMs1 = !msReaderPointerAcc->useLazyLoading()
                              && !msReaderPointerAcc->ptr->hasIonMobility()
                              && m_pythiaParameters.ms1IntensityMinForScoring <= 0.0;
    if (canUseDirectMs1) {
        constexpr int msLevel = 1;
        QMap<ScanNumber, ScanPoints*> ms1FramePtrs;
        e = m_msReaderPointerAcc->ptr->getScanPoints(msLevel, &ms1FramePtrs); ree;
        if (!ms1FramePtrs.isEmpty()) {
            m_msFrameMS1 = new MsFrame;
            e = m_msFrameMS1->init(ms1FramePtrs, m_msReaderPointerAcc->ptr->getScanNumberVsScanTime()); ree;

            m_turboXICMS1 = new TurboXIC();
            e = m_turboXICMS1->init(m_msFrameMS1->frameIndexVsScanPoints()); ree;
        }
    } else {
        if (msReaderPointerAcc->useLazyLoading()) {
            e = m_msReaderPointerAcc->ptr->getMzTargetScanPoints(
                S_GLOBAL_SETTINGS.MS1Key,
                &m_ms1ScanNumberVsScanPoints
                ); ree;
        }
        else {
            constexpr int msLevel = 1;
            e = m_msReaderPointerAcc->ptr->getScanPoints(msLevel, &m_ms1ScanNumberVsScanPoints); ree;
        }

        if (!m_ms1ScanNumberVsScanPoints.isEmpty()) {
            filterMs1ScanPointsByIntensityThreshold(
                static_cast<float>(m_pythiaParameters.ms1IntensityMinForScoring),
                &m_ms1ScanNumberVsScanPoints
                );

            QMap<ScanNumber, ScanPoints*> ms1FramePtrs;

            for (auto it = m_ms1ScanNumberVsScanPoints.begin(); it != m_ms1ScanNumberVsScanPoints.end(); ++it) {
                ms1FramePtrs.insert(it.key(), &it.value());
            }

            m_msFrameMS1 = new MsFrame;
            e = m_msFrameMS1->init(ms1FramePtrs, m_msReaderPointerAcc->ptr->getScanNumberVsScanTime()); ree;

            m_turboXICMS1 = new TurboXIC();
            e = m_turboXICMS1->init(m_msFrameMS1->frameIndexVsScanPoints()); ree;
        }
    }

	if (!diaTargetFrames.isEmpty()) {
		m_diaTargetFrames = diaTargetFrames;
		e = buildMzTargetKeyVsMsFrames(); ree;
	}

    e = buildAveragineTable(); ree;

    ERR_RETURN
}

Err TargetDecoyCandidatePairScoretron2::buildMzTargetKeyVsMsFrames() {

    ERR_INIT

    e = ErrorUtils::isNotEmpty(m_diaTargetFrames); ree;
    e = ErrorUtils::isNotEmpty(m_scanNumberVsScanTime); ree;

    clearTargetKeyScoringContextCache();

    for (auto it = m_mzTargetKeyVsMsFramePntr.begin(); it != m_mzTargetKeyVsMsFramePntr.end(); ++it) {
        delete it.value();
        m_mzTargetKeyVsMsFramePntr[it.key()] = nullptr;
    }

    struct FrameInitItem {
        MzTargetKey key;
        const QMap<ScanNumber, ScanPoints*> *scanPoints = nullptr;
    };
    QVector<FrameInitItem> items;
    items.reserve(m_diaTargetFrames.size());
    for (auto it = m_diaTargetFrames.constBegin(); it != m_diaTargetFrames.constEnd(); ++it) {
        items.push_back({it.key(), &it.value()});
    }

    const QMap<ScanNumber, ScanTime> *scanTimePtr = &m_scanNumberVsScanTime;
    QVector<QFuture<QPair<Err, MsFrame*>>> futures;
    futures.reserve(items.size());
    for (const FrameInitItem &item : items) {
        const QMap<ScanNumber, ScanPoints*> *scanPointsPtr = item.scanPoints;
        futures.push_back(QtConcurrent::run([scanPointsPtr, scanTimePtr]() -> QPair<Err, MsFrame*> {
            auto *msFrame = new MsFrame();
            const Err err = msFrame->init(*scanPointsPtr, *scanTimePtr);
            if (err != eNoError) {
                delete msFrame;
                return {err, nullptr};
            }
            return {eNoError, msFrame};
        }));
    }

    for (int i = 0; i < items.size(); ++i) {
        const QPair<Err, MsFrame*> result = futures[i].result();
        if (result.first != eNoError) {
            e = result.first;
            for (int j = i + 1; j < items.size(); ++j) {
                delete futures[j].result().second;
            }
            return e;
        }
        m_mzTargetKeyVsMsFramePntr.insert(items.at(i).key, result.second);
    }

    ERR_RETURN
}

Err TargetDecoyCandidatePairScoretron2::buildAveragineTable() {

    ERR_INIT

    for (int nominalMass = 300; nominalMass < 10000; nominalMass += 10) {
        QVector<float> preMonoIncluded = {0.0f};
        const QVector<double> isoDis = IsotopicDistributionBuilder::getIsotopicDistribution(static_cast<double>(nominalMass));
        constexpr int maxAveragineVecLength = 3;
        preMonoIncluded.append({isoDis.begin(), isoDis.begin() + maxAveragineVecLength});
        m_averagineTable.insert(nominalMass, preMonoIncluded);
    }

    e = ErrorUtils::isNotEmpty(m_averagineTable); ree;

    ERR_RETURN
}

QMap<MzTargetKey, QMap<ScanNumber, ScanPoints*>>* TargetDecoyCandidatePairScoretron2::diaTargetFrames() {
    return &m_diaTargetFrames;
}

QMap<ScanNumber, ScanPoints>* TargetDecoyCandidatePairScoretron2::ms1ScanNumberVsScanPoints() {
    return &m_ms1ScanNumberVsScanPoints;
}

QMap<MzTargetKey, MsFrame*> TargetDecoyCandidatePairScoretron2::mzTargetKeyVsMsFramePntr() {
    return m_mzTargetKeyVsMsFramePntr;
}

void TargetDecoyCandidatePairScoretron2::clearTargetKeyScoringContextCache() const {
    m_targetKeyScoringContextCache.clear();
}

Err TargetDecoyCandidatePairScoretron2::reloadTurboXICMS1() {

    ERR_INIT

    e = ErrorUtils::isNotEmpty(m_ms1ScanNumberVsScanPoints); ree;

    delete m_turboXICMS1;
    delete m_msFrameMS1;

    filterMs1ScanPointsByIntensityThreshold(
        static_cast<float>(m_pythiaParameters.ms1IntensityMinForScoring),
        &m_ms1ScanNumberVsScanPoints
        );

    QMap<ScanNumber, ScanPoints*> ms1FramePtrs;
    for (auto it = m_ms1ScanNumberVsScanPoints.begin(); it != m_ms1ScanNumberVsScanPoints.end(); ++it) {
        ms1FramePtrs.insert(it.key(), &it.value());
    }

    m_msFrameMS1 = new MsFrame;
    e = m_msFrameMS1->init(ms1FramePtrs, m_msReaderPointerAcc->ptr->getScanNumberVsScanTime()); ree;

    m_turboXICMS1 = new TurboXIC();
    e = m_turboXICMS1->init(m_msFrameMS1->frameIndexVsScanPoints()); ree;

    ERR_RETURN
}

namespace {

    Err ensureTargetScanPointsLoaded(
        const TargetDecoyPairParallelInput &pi,
        QMap<ScanNumber, ScanPoints> *scanNumberVsScanPoints
        ) {

        ERR_INIT

        if (!scanNumberVsScanPoints->isEmpty()) {
            ERR_RETURN
        }

        e = ErrorUtils::isTrue(pi.msReaderPointerAcc != nullptr, eValueError); ree;
        e = ErrorUtils::isTrue(!pi.msReaderPointerAcc->ptr.isNull(), eValueError); ree;

        e = pi.msReaderPointerAcc->ptr->getMzTargetScanPoints(pi.targetKey, scanNumberVsScanPoints); ree;

        if (pi.msCalibratomatic.isInitCalMS2()) {
            e = pi.msCalibratomatic.recalibrateScanPoints(
                MSLevelEnum::MS2,
                scanNumberVsScanPoints
                ); ree;
        }

        ERR_RETURN
    }

    Err initLocalMs2Frame(
        const TargetDecoyPairParallelInput &pi,
        QMap<ScanNumber, ScanPoints> *scanNumberVsScanPoints,
        MsFrame *msFrameMzTarget
        ) {

        ERR_INIT

        if (pi.msFrameMzTarget != nullptr) {
            ERR_RETURN
        }

        e = ensureTargetScanPointsLoaded(pi, scanNumberVsScanPoints); ree;

        QMap<ScanNumber, ScanPoints*> scanNumberVsScanPointsPntrs;
        for (auto it = scanNumberVsScanPoints->begin(); it != scanNumberVsScanPoints->end(); ++it) {
            scanNumberVsScanPointsPntrs.insert(it.key(), &it.value());
        }

        e = msFrameMzTarget->init(
            scanNumberVsScanPointsPntrs,
            pi.scanNumberVsScanTime
            ); ree;

        ERR_RETURN
    }

    Err buildCentroidMs2IonMobilityIndex(
        const TargetDecoyPairParallelInput &pi,
        QMap<ScanNumber, ScanPoints> *scanNumberVsScanPoints,
        const MsFrame &msFrameMzTarget,
        Ms2IonMobilityIndexStorage *indexStorage
        ) {

        ERR_INIT

        e = ErrorUtils::isTrue(pi.msReaderPointerAcc != nullptr, eValueError); ree;
        e = ErrorUtils::isTrue(!pi.msReaderPointerAcc->ptr.isNull(), eValueError); ree;

        e = ensureTargetScanPointsLoaded(pi, scanNumberVsScanPoints); ree;

        QMap<ScanNumber, const MsAlignedPointData*> scanNumberVsAlignedPointData;
        e = pi.msReaderPointerAcc->ptr->getMzTargetAlignedPointData(
            pi.targetKey,
            &scanNumberVsAlignedPointData
            ); ree;

        e = indexStorage->centroidIndex.init(
            *scanNumberVsScanPoints,
            scanNumberVsAlignedPointData,
            msFrameMzTarget
            ); ree;

        if (indexStorage->centroidIndex.isInit()) {
            indexStorage->indexPntr = &indexStorage->centroidIndex;
        }

        ERR_RETURN
    }

    Err buildMs2IonMobilityIndex(
        const TargetDecoyPairParallelInput &pi,
        bool needsMs2IonMobilityIndex,
        QMap<ScanNumber, ScanPoints> *scanNumberVsScanPoints,
        const MsFrame *msFrameMzTarget,
        Ms2IonMobilityIndexStorage *indexStorage
        ) {

        ERR_INIT

        if (!needsMs2IonMobilityIndex
            || msFrameMzTarget == nullptr
            || !msFrameMzTarget->isValid()) {
            ERR_RETURN
        }

        if (pi.msReaderPointerAcc == nullptr
            || pi.msReaderPointerAcc->ptr.isNull()
            || !pi.msReaderPointerAcc->ptr->hasIonMobility()) {
            ERR_RETURN
        }

        e = buildCentroidMs2IonMobilityIndex(
            pi,
            scanNumberVsScanPoints,
            *msFrameMzTarget,
            indexStorage
            ); ree;

        ERR_RETURN
    }

    Err buildTargetKeyScoringContext(
        const TargetDecoyPairParallelInput &pi,
        TargetKeyScoringContext *context
        ) {

        ERR_INIT

        e = ErrorUtils::isTrue(context != nullptr, eValueError); ree;

        context->ownedScanPoints.clear();
        context->ownedMsFrameMzTarget.clear();
        context->ownedTurboXicMS2.clear();
        context->ownedMs2IonMobilityIndex.clear();
        context->msFrameMzTarget = pi.msFrameMzTarget;
        context->turboXicMS2 = pi.turboXicMS2;
        context->ms2IonMobilityIndex = nullptr;

        const bool needsMs2IonMobilityIndex = readerHasIonMobility(pi.msReaderPointerAcc)
            && containsMs2IonMobilityFeature(pi.features);
        const bool needsOwnedScanPoints = context->msFrameMzTarget == nullptr
            || needsMs2IonMobilityIndex;

        if (needsOwnedScanPoints) {
            if (!pi.diaTargetFrame.isEmpty()) {
                for (auto it = pi.diaTargetFrame.constBegin(); it != pi.diaTargetFrame.constEnd(); ++it) {
                    if (it.value() != nullptr) {
                        context->ownedScanPoints.insert(it.key(), *it.value());
                    }
                }
            }
            else if (pi.msReaderPointerAcc != nullptr && !pi.msReaderPointerAcc->ptr.isNull()) {
                e = ensureTargetScanPointsLoaded(
                    pi,
                    &context->ownedScanPoints
                    ); ree;
            }
        }

        if (context->msFrameMzTarget == nullptr) {
            if (context->ownedScanPoints.isEmpty()) {
                ERR_RETURN
            }

            QMap<ScanNumber, ScanPoints*> scanNumberVsScanPointsPntrs;
            for (auto it = context->ownedScanPoints.begin(); it != context->ownedScanPoints.end(); ++it) {
                scanNumberVsScanPointsPntrs.insert(it.key(), &it.value());
            }

            context->ownedMsFrameMzTarget.reset(new MsFrame);
            e = context->ownedMsFrameMzTarget->init(
                scanNumberVsScanPointsPntrs,
                pi.scanNumberVsScanTime
                ); ree;
            context->msFrameMzTarget = context->ownedMsFrameMzTarget.data();
        }

        if (context->turboXicMS2 == nullptr
            && context->msFrameMzTarget != nullptr
            && context->msFrameMzTarget->isValid()) {
            context->ownedTurboXicMS2.reset(new TurboXIC);
            e = context->ownedTurboXicMS2->init(context->msFrameMzTarget->frameIndexVsScanPoints()); ree;
            context->turboXicMS2 = context->ownedTurboXicMS2.data();
        }

        if (needsMs2IonMobilityIndex
            && context->msFrameMzTarget != nullptr
            && context->msFrameMzTarget->isValid()
            && !context->ownedScanPoints.isEmpty()) {
            QMap<ScanNumber, const MsAlignedPointData*> scanNumberVsAlignedPointData;
            e = pi.msReaderPointerAcc->ptr->getMzTargetAlignedPointData(
                pi.targetKey,
                &scanNumberVsAlignedPointData
                ); ree;

            context->ownedMs2IonMobilityIndex.reset(new CentroidMs2IonMobilityIndex);
            e = context->ownedMs2IonMobilityIndex->init(
                context->ownedScanPoints,
                scanNumberVsAlignedPointData,
                *context->msFrameMzTarget
                ); ree;

            if (context->ownedMs2IonMobilityIndex->isInit()) {
                context->ms2IonMobilityIndex = context->ownedMs2IonMobilityIndex.data();
            }
        }

        ERR_RETURN
    }

    bool containsMs2IonMobilityFeature(const QVector<Features> &features) {
        return features.contains(Ms2IonMobilityWeightedDelta)
            || features.contains(Ms2IonMobilityWeightedDeltaAbs)
            || features.contains(Ms2IonMobilityApexDeltaAbsMean)
            || features.contains(Ms2IonMobilityMatchedIonFraction)
            || features.contains(Ms2IonMobilityMatchedIonFractionWeighted)
            || features.contains(Ms2IonMobilityMatchedTop3IonFraction)
            || features.contains(Ms2IonMobilityRtApexAgreementFraction);
    }

    constexpr float LIBRARY_IM_FILTER_PAD_ONE_OVER_K0 = 0.03f;
    constexpr float LIBRARY_IM_FILTER_FALLBACK_HALF_WIDTH_ONE_OVER_K0 = 0.15f;

    bool isLibraryIonMobilityInAcquisitionWindow(
        const TargetDecoyCandidatePair *candidate,
        const MsScanInfo &msScanInfo
        ) {

        if (candidate == nullptr) {
            return false;
        }

        const float libraryIonMobility = candidate->iIM();
        if (libraryIonMobility <= 0.0f || msScanInfo.ionMobilityDriftTime <= 0.0f) {
            return true;
        }

        float windowLower = msScanInfo.ionMobilityWindowLower;
        float windowUpper = msScanInfo.ionMobilityWindowUpper;
        if (windowLower <= 0.0f || windowUpper <= 0.0f || windowUpper < windowLower) {
            windowLower = msScanInfo.ionMobilityDriftTime - LIBRARY_IM_FILTER_FALLBACK_HALF_WIDTH_ONE_OVER_K0;
            windowUpper = msScanInfo.ionMobilityDriftTime + LIBRARY_IM_FILTER_FALLBACK_HALF_WIDTH_ONE_OVER_K0;
        }

        windowLower -= LIBRARY_IM_FILTER_PAD_ONE_OVER_K0;
        windowUpper += LIBRARY_IM_FILTER_PAD_ONE_OVER_K0;
        return windowLower <= libraryIonMobility && libraryIonMobility <= windowUpper;
    }

    bool candidateMatchesMsScanInfo(
        const TargetDecoyCandidatePair *candidate,
        float mzMin,
        float mzMax,
        bool useIonMobilityFilter,
        const MsScanInfo &msScanInfo
        ) {
        if (candidate == nullptr) {
            return false;
        }
        const float precursorMz = candidate->mz(false);
        if (!(mzMin <= precursorMz && precursorMz <= mzMax)) {
            return false;
        }
        return !useIonMobilityFilter
            || isLibraryIonMobilityInAcquisitionWindow(candidate, msScanInfo);
    }

    struct MzCandidateEntry {
        float mz;
        int originalIndex;
    };

    struct SortedMzCandidateIndex {
        std::vector<MzCandidateEntry> entries;
        std::vector<int> nanIndices;
    };

    SortedMzCandidateIndex buildSortedMzCandidateIndex(
        const QVector<TargetDecoyCandidatePair*> &allCandidates
        ) {

        SortedMzCandidateIndex index;
        index.entries.reserve(static_cast<std::size_t>(allCandidates.size()));
        for (int i = 0; i < allCandidates.size(); ++i) {
            TargetDecoyCandidatePair *candidate = allCandidates.at(i);
            if (candidate == nullptr) {
                continue;
            }
            const float mz = candidate->mz(false);
            if (std::isnan(mz)) {
                index.nanIndices.push_back(i);
                continue;
            }
            index.entries.push_back({mz, i});
        }
        ParallelUtils::parallelSort(
            index.entries.begin(),
            index.entries.end(),
            [](const MzCandidateEntry &left, const MzCandidateEntry &right) {
                return left.mz < right.mz
                    || (left.mz == right.mz && left.originalIndex < right.originalIndex);
            });
        return index;
    }

    QVector<TargetDecoyCandidatePair*> filterCandidatesForMsScanInfoIndexed(
        const QVector<TargetDecoyCandidatePair*> &allCandidates,
        const SortedMzCandidateIndex &mzIndex,
        const MsScanInfo &msScanInfo,
        const PythiaParameters &pythiaParameters
        ) {

        const float mzMin = msScanInfo.precursorTargetMz
                          - (msScanInfo.isoWindowLower + pythiaParameters.precursorExtractionWindowThomsons);
        const float mzMax = msScanInfo.precursorTargetMz
                          + (msScanInfo.isoWindowUpper + pythiaParameters.precursorExtractionWindowThomsons);
        if (mzIndex.entries.empty() || !(mzMin <= mzMax)) {
            return {};
        }

        const auto first = std::lower_bound(
            mzIndex.entries.begin(),
            mzIndex.entries.end(),
            mzMin,
            [](const MzCandidateEntry &entry, float mz) { return entry.mz < mz; });
        const auto last = std::upper_bound(
            first,
            mzIndex.entries.end(),
            mzMax,
            [](float mz, const MzCandidateEntry &entry) { return mz < entry.mz; });

        std::vector<int> matchingIndices;
        matchingIndices.reserve(static_cast<std::size_t>(std::distance(first, last)));
        const bool useIonMobilityFilter = msScanInfo.ionMobilityDriftTime > 0.0f;
        for (auto it = first; it != last; ++it) {
            TargetDecoyCandidatePair *candidate = allCandidates.at(it->originalIndex);
            if (candidateMatchesMsScanInfo(
                    candidate,
                    mzMin,
                    mzMax,
                    useIonMobilityFilter,
                    msScanInfo
                    )) {
                matchingIndices.push_back(it->originalIndex);
            }
        }
        std::sort(matchingIndices.begin(), matchingIndices.end());

        QVector<TargetDecoyCandidatePair*> filteredCandidates(static_cast<int>(matchingIndices.size()));
        TargetDecoyCandidatePair **filteredData = filteredCandidates.data();
        for (std::size_t i = 0; i < matchingIndices.size(); ++i) {
            filteredData[i] = allCandidates.at(matchingIndices[i]);
        }
        return filteredCandidates;
    }

    struct CalculateAdaptiveSliceCountFunctor {
        typedef int result_type;

        int targetChunkSize;
        int minChunkSize;

        int operator()(int candidateCount) const {
            return TargetDecoyCandidatePairScoretronUtils::calculateSliceCount(
                candidateCount,
                targetChunkSize,
                minChunkSize
                );
        }
    };

    struct FilterCandidatesForMsScanInfoIndexedFunctor {
        typedef QVector<TargetDecoyCandidatePair*> result_type;

        const QVector<TargetDecoyCandidatePair*> *allCandidates;
        const SortedMzCandidateIndex *mzIndex;
        const PythiaParameters *pythiaParameters;

        QVector<TargetDecoyCandidatePair*> operator()(const MsScanInfo &msScanInfo) const {
            return filterCandidatesForMsScanInfoIndexed(
                *allCandidates,
                *mzIndex,
                msScanInfo,
                *pythiaParameters
                );
        }
    };

    QVector<QPair<Err, QVector<QPair<CandidateScoresTarget, CandidateScoresDecoy>>>> parallelScoreLogic(
            const QVector<TargetDecoyPairParallelInput> &inputs
            ) {

        ERR_INIT

        QElapsedTimer et;
        et.start();

        e = ErrorUtils::isNotEmpty(inputs); rree;

        QVector<QPair<Err, QVector<QPair<CandidateScoresTarget, CandidateScoresDecoy>>>> outputs;

        for (const TargetDecoyPairParallelInput &pi : inputs) {

        	if (pi.turboXicMS1) {
        		e = ErrorUtils::isTrue(pi.turboXicMS1->isInit()); rree;
        	}

            QVector<TargetDecoyCandidatePair*> targetDecoyPointers = sliceTargetDecoyPointers(
                pi.targetDecoyPointers,
                pi.candidateSliceIndex,
                pi.candidateSliceCount
                );

            MsFrame *msFrameMzTargetPntr = pi.msFrameMzTarget;
            TurboXIC *turboXicMS2Pntr = pi.turboXicMS2;
            Ms2IonMobilityIndexBase *ms2IonMobilityIndexPntr = nullptr;
            if (pi.targetKeyContext != nullptr) {
                msFrameMzTargetPntr = pi.targetKeyContext->msFrameMzTarget;
                turboXicMS2Pntr = pi.targetKeyContext->turboXicMS2;
                ms2IonMobilityIndexPntr = pi.targetKeyContext->ms2IonMobilityIndex;
            }

            if (targetDecoyPointers.isEmpty()) {
                qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed()) << pi.targetKey << "Target key is empty";
                continue;
            }

            const int scoringTopNMs2Ions = pi.topNMs2Ions;

            QVector<QPair<CandidateScoresTarget, CandidateScoresDecoy>> allCandidateScores;
            allCandidateScores.reserve(targetDecoyPointers.size() * 2);
            quint64 zeroTargetDecoyScorePairs = 0;

            MsCalibratomatic msCalibratomatic = pi.msCalibratomatic;

            XICPeakManager xicPeakManager;
            if (turboXicMS2Pntr != nullptr && turboXicMS2Pntr->isInit()) {
                e = xicPeakManager.init(
                    targetDecoyPointers,
                    scoringTopNMs2Ions,
                    static_cast<float>(pi.pythiaParameters.ms2ExtractionWidthPPM),
                    turboXicMS2Pntr
                    ); rree;
            }
            else {
                e = xicPeakManager.init(
                    *msFrameMzTargetPntr,
                    targetDecoyPointers,
                    scoringTopNMs2Ions,
                    static_cast<float>(pi.pythiaParameters.ms2ExtractionWidthPPM)
                    ); rree;
            }

            const bool hasReaderIonMobility = readerHasIonMobility(pi.msReaderPointerAcc);
            const bool hasLibraryIonMobility = hasReaderIonMobility
                && std::any_of(
                    targetDecoyPointers.constBegin(),
                    targetDecoyPointers.constEnd(),
                    [](const TargetDecoyCandidatePair *tdcp) {
                        return tdcp != nullptr && tdcp->iIM() > 0.0f;
                    }
                    );
            if (!hasLibraryIonMobility) {
                ms2IonMobilityIndexPntr = nullptr;
            }

            const float scanTimeRange = pi.scanTimeMinMax.second - pi.scanTimeMinMax.first;
            CandidateScorertron candidateScorertron;
            e = candidateScorertron.init(
                pi.pythiaParameters,
                pi.msCalibratomatic,
                pi.targetKey,
                scoringTopNMs2Ions,
                pi.minPeakCount,
                scanTimeRange,
                pi.averagineTable,
                pi.features,
                pi.useTopNIntegrationsParameter,
                &xicPeakManager,
                msFrameMzTargetPntr,
                pi.turboXicMS1,
                pi.msFrameMS1,
                pi.msReaderPointerAcc,
                ms2IonMobilityIndexPntr
                ); rree;
            candidateScorertron.setUseAdaptiveIonMobilityCentering(
                pi.useAdaptiveIonMobilityCentering
                );
            candidateScorertron.setIonMobilityToleranceOverride(
                pi.ionMobilityToleranceOverride
                );

            for (TargetDecoyCandidatePair* tdcp : targetDecoyPointers) {
                QVector<MS2Ion> ms2TargetIons = tdcp->ms2IonsTarget();

                if (ms2TargetIons.isEmpty()) {
                    continue;
                }

                QVector<MS2Ion> ms2DecoyIons;
                if (tdcp->isDecoy()) {
                    // Important: if the library entry was marked as a decoy, we must be
                    // careful to handle it correctly in this scoring step. Specifically,
                    // the "target" ions should be treated as a decoy while the "decoy"
                    // ions should be treated as a target.
                    ms2DecoyIons = ms2TargetIons;
                    ms2TargetIons = tdcp->ms2IonsDecoy();
                } else {
                    ms2DecoyIons = tdcp->ms2IonsDecoy();
                }

                CandidateScores candidateScoresTarget;
                candidateScoresTarget.isDecoy = false;
                e = candidateScorertron.calculateScores(
                        ms2TargetIons,
                        pi.weights,
                        tdcp,
                        &candidateScoresTarget
                        ); rree;

                CandidateScores candidateScoresDecoy;
                candidateScoresDecoy.isDecoy = true;
                e = candidateScorertron.calculateScores(
                        ms2DecoyIons,
                        pi.weights,
                        tdcp,
                        &candidateScoresDecoy
                        ); rree;

                if (
                    (candidateScoresTarget.featuresArray.isEmpty()
                     || MathUtils::tZero(candidateScoresTarget.featuresArray[CosineSimSum100]))
                    && (candidateScoresDecoy.featuresArray.isEmpty()
                        || MathUtils::tZero(candidateScoresDecoy.featuresArray[CosineSimSum100]))
                    ) {
                    zeroTargetDecoyScorePairs++;
                    continue;
                }

                allCandidateScores.push_back({candidateScoresTarget, candidateScoresDecoy});
            }

            if (pi.pythiaParameters.writeFullCandidateDebug) {
                candidateScorertron.printScoringDiagnosticsIfEnabled();
                qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed())
                         << "Radiant candidate scoring diagnostics target_key="
                         << pi.targetKey
                         << "zero_target_decoy_score_pairs="
                         << zeroTargetDecoyScorePairs
                         << "emitted_pairs="
                         << allCandidateScores.size();
            }

            if (pi.pythiaParameters.verbosity > 0) {
                qDebug() << "Target key processed in" << pi.targetKey << et.restart() << "mSec";
            }

            outputs.push_back({e, std::move(allCandidateScores)});
        }

        return outputs;
    }

}//namespace
Err TargetDecoyCandidatePairScoretron2::scoreTargetDecoyPairs(
        const QVector<Features> &features,
        int topNMS2Ions,
        const MsCalibratomatic &msCalibratomatic,
        float minPeakCount,
        int threadCount,
        bool useTopNIntegrationsParameter,
        const QMap<MzTargetKey, TurboXIC*> &mzTargetKeyVsTurboXicPntrs,
        const QVector<float> &weights,
        QMap<MzTargetKey, QVector<TargetDecoyCandidatePair*>> *mzTargetKeyVsTargetDecoyCandidatePointers,
        std::vector<QPair<CandidateScoresTarget, CandidateScoresDecoy>> *candidateScoresPairsVec
        ) const {

    ERR_INIT

    e = ErrorUtils::isTrue(m_pythiaParameters.isValid()); ree;
    e = ErrorUtils::isTrue(m_msReaderPointerAcc->ptr->isInit()); ree;
    e = ErrorUtils::isFalse(m_diaTargetFrames.isEmpty()); ree;
    e = ErrorUtils::isNotEmpty(m_scanNumberVsScanTime); ree;
    e = ErrorUtils::isNotEmpty(features); ree;

    candidateScoresPairsVec->clear();

    if (m_msReaderPointerAcc->useLazyLoading() && msCalibratomatic.isInitCalMS2()) {
        // Lazy target scan points are recalibrated during context build.  Since
        // coefficients can change between scoreTargetDecoyPairs invocations,
        // force rebuild to avoid reusing stale recalibrated point sets.
        clearTargetKeyScoringContextCache();
    }

    QVector<TargetDecoyPairParallelInput> parallelInputs;
    e = buildParallelInput(
            features,
            topNMS2Ions,
            m_scanTimeMinMax,
            msCalibratomatic,
            minPeakCount,
            useTopNIntegrationsParameter,
            mzTargetKeyVsTurboXicPntrs,
            weights,
            mzTargetKeyVsTargetDecoyCandidatePointers,
            &parallelInputs
            ); ree;

    for (TargetDecoyPairParallelInput &parallelInput : parallelInputs) {
        const bool cachedContextExists
            = m_targetKeyScoringContextCache.contains(parallelInput.targetKey);
        const TargetKeyScoringContext *cachedContext = cachedContextExists
            ? m_targetKeyScoringContextCache.value(parallelInput.targetKey).data()
            : nullptr;
        const bool needsMs2IonMobilityIndex = readerHasIonMobility(parallelInput.msReaderPointerAcc)
            && containsMs2IonMobilityFeature(parallelInput.features);
        const bool missingRequiredMs2IonMobilityIndex = cachedContext != nullptr
            && needsMs2IonMobilityIndex
            && cachedContext->ms2IonMobilityIndex == nullptr;
        const bool incompatibleCachedContext = cachedContextExists
            && !cachedTargetKeyContextIsCompatible(
                parallelInput.msFrameMzTarget,
                parallelInput.turboXicMS2,
                cachedContext
                );
        if (!cachedContextExists
            || incompatibleCachedContext
            || missingRequiredMs2IonMobilityIndex) {
            auto context = QSharedPointer<TargetKeyScoringContext>::create();
            e = buildTargetKeyScoringContext(parallelInput, context.data()); ree;
            m_targetKeyScoringContextCache.insert(parallelInput.targetKey, context);
        }

        parallelInput.targetKeyContext = m_targetKeyScoringContextCache.value(parallelInput.targetKey).data();
    }

    QVector<QVector<TargetDecoyPairParallelInput>> parallelInputsTranched;
    e = ParallelUtils::trancheVectorForParallelization(
            parallelInputs,
            threadCount,
            &parallelInputsTranched
            ); ree;

    const auto filterEmptyTranchesTerminatorLogic = [](const QVector<TargetDecoyPairParallelInput> &input) {
        return input.isEmpty();
    };
    const auto terminator = std::remove_if(
        parallelInputsTranched.begin(),
        parallelInputsTranched.end(),
        filterEmptyTranchesTerminatorLogic
        );
    parallelInputsTranched.erase(terminator, parallelInputsTranched.end());

    e = ErrorUtils::isNotEmpty(parallelInputsTranched); ree;

#define PARALLEL_SCORE
#ifdef PARALLEL_SCORE
    QFuture<QVector<QPair<Err, QVector<QPair<CandidateScoresTarget, CandidateScoresDecoy>>>>> futures = QtConcurrent::mapped(
            parallelInputsTranched,
            parallelScoreLogic
            );
    futures.waitForFinished();

    size_t totalPairs = 0;
    for (const QVector<QPair<Err, QVector<QPair<CandidateScoresTarget, CandidateScoresDecoy>>>> &results : futures) {
        for (const QPair<Err, QVector<QPair<CandidateScoresTarget, CandidateScoresDecoy>>> &r : results) {
            e = r.first; ree;
            totalPairs += static_cast<size_t>(r.second.size());
        }
    }
    candidateScoresPairsVec->reserve(candidateScoresPairsVec->size() + totalPairs);

    for (const QVector<QPair<Err, QVector<QPair<CandidateScoresTarget, CandidateScoresDecoy>>>> &results : futures) {

        const QVector<QPair<Err, QVector<QPair<CandidateScoresTarget, CandidateScoresDecoy>>>> &result = results;
        for (const QPair<Err, QVector<QPair<CandidateScoresTarget, CandidateScoresDecoy>>> &r : result) {
            const QVector<QPair<CandidateScoresTarget, CandidateScoresDecoy>> &candidateScoresTargetMz = r.second;
            candidateScoresPairsVec->insert(
                candidateScoresPairsVec->end(),
                candidateScoresTargetMz.begin(),
                candidateScoresTargetMz.end()
                );
        }
    }
#else
    for(const QVector<TargetDecoyPairParallelInput> &tdppis : parallelInputsTranched) {

        const QVector<QPair<Err, QVector<QPair<CandidateScoresTarget, CandidateScoresDecoy>>>> results = parallelScoreLogic(
                tdppis
                ); ree;

        for (const QPair<Err, QVector<QPair<CandidateScoresTarget, CandidateScoresDecoy>>> &res : results) {
            e = res.first; ree;
            candidateScoresPairsVec->insert(
                candidateScoresPairsVec->end(),
                res.second.begin(),
                res.second.end()
                );
        }
    }
#endif

    ERR_RETURN
}

Err TargetDecoyCandidatePairScoretron2::scoreTargetDecoyPairs(
        const QVector<Features> &features,
        int topNMS2Ions,
        const MsCalibratomatic &msCalibratomatic,
        float minPeakCount,
        int threadCount,
        bool useTopNIntegrationsParameter,
        const QVector<MsScanInfo> &msScanInfos,
        const QVector<float> &weights,
        QVector<TargetDecoyCandidatePair*> *targetDecoyCandidateAllPntrs,
        std::vector<QPair<CandidateScoresTarget, CandidateScoresDecoy>> *candidateScoresPairsVec,
        bool evictScanPointsOnComplete
        ) const {

    ERR_INIT

    e = ErrorUtils::isTrue(m_pythiaParameters.isValid()); ree;
    e = ErrorUtils::isTrue(m_msReaderPointerAcc->ptr->isInit()); ree;
    e = ErrorUtils::isFalse(m_diaTargetFrames.isEmpty()); ree;
    e = ErrorUtils::isNotEmpty(m_scanNumberVsScanTime); ree;
    e = ErrorUtils::isNotEmpty(features); ree;

    candidateScoresPairsVec->clear();

    if (m_msReaderPointerAcc->useLazyLoading() && msCalibratomatic.isInitCalMS2()) {
        // Lazy target scan points are recalibrated during context build.  Since
        // coefficients can change between scoreTargetDecoyPairs invocations,
        // force rebuild to avoid reusing stale recalibrated point sets.
        clearTargetKeyScoringContextCache();
    }

    const QString inputFilePath = m_msReaderPointerAcc->ptr->filePath();
    const bool isMzMLPath = inputFilePath.endsWith(QStringLiteral(".mzML"), Qt::CaseInsensitive)
        || inputFilePath.endsWith(QStringLiteral(".mzML.gz"), Qt::CaseInsensitive);
    const bool requiresConcurrentIonMobilityReaderAccess
        = readerHasIonMobility(m_msReaderPointerAcc)
        && containsMs2IonMobilityFeature(features);
    if (!isMzMLPath || requiresConcurrentIonMobilityReaderAccess) {
        QVector<TargetDecoyPairParallelInput> parallelInputs;
        e = buildParallelInput(
                features,
                topNMS2Ions,
                m_scanTimeMinMax,
                msCalibratomatic,
                minPeakCount,
                useTopNIntegrationsParameter,
                msScanInfos,
                weights,
                targetDecoyCandidateAllPntrs,
                &parallelInputs
                ); ree;

        for (TargetDecoyPairParallelInput &parallelInput : parallelInputs) {
            const bool cachedContextExists
                = m_targetKeyScoringContextCache.contains(parallelInput.targetKey);
            const TargetKeyScoringContext *cachedContext = cachedContextExists
                ? m_targetKeyScoringContextCache.value(parallelInput.targetKey).data()
                : nullptr;
            const bool needsMs2IonMobilityIndex = readerHasIonMobility(parallelInput.msReaderPointerAcc)
                && containsMs2IonMobilityFeature(parallelInput.features);
            const bool missingRequiredMs2IonMobilityIndex = cachedContext != nullptr
                && needsMs2IonMobilityIndex
                && cachedContext->ms2IonMobilityIndex == nullptr;
            const bool incompatibleCachedContext = cachedContextExists
                && !cachedTargetKeyContextIsCompatible(
                    parallelInput.msFrameMzTarget,
                    parallelInput.turboXicMS2,
                    cachedContext
                    );
            if (!cachedContextExists
                || incompatibleCachedContext
                || missingRequiredMs2IonMobilityIndex) {
                auto context = QSharedPointer<TargetKeyScoringContext>::create();
                e = buildTargetKeyScoringContext(parallelInput, context.data()); ree;
                m_targetKeyScoringContextCache.insert(parallelInput.targetKey, context);
            }

            parallelInput.targetKeyContext = m_targetKeyScoringContextCache.value(parallelInput.targetKey).data();
        }

        QVector<QVector<TargetDecoyPairParallelInput>> parallelInputsTranched;
        e = ParallelUtils::trancheVectorForParallelization(
                parallelInputs,
                threadCount,
                &parallelInputsTranched
                ); ree;

        const auto filterEmptyTranchesTerminatorLogic = [](const QVector<TargetDecoyPairParallelInput> &input) {
            return input.isEmpty();
        };
        const auto terminator = std::remove_if(
            parallelInputsTranched.begin(),
            parallelInputsTranched.end(),
            filterEmptyTranchesTerminatorLogic
            );
        parallelInputsTranched.erase(terminator, parallelInputsTranched.end());
        e = ErrorUtils::isNotEmpty(parallelInputsTranched); ree;

        QFuture<QVector<QPair<Err, QVector<QPair<CandidateScoresTarget, CandidateScoresDecoy>>>>> futures = QtConcurrent::mapped(
                parallelInputsTranched,
                parallelScoreLogic
                );
        futures.waitForFinished();
        size_t totalPairs = 0;
        for (const auto &results : futures) {
            for (const auto &result : results) {
                totalPairs += static_cast<size_t>(result.second.size());
            }
        }
        candidateScoresPairsVec->reserve(totalPairs);
        for (const auto &results : futures) {
            for (const auto &result : results) {
                e = result.first; ree;
                candidateScoresPairsVec->insert(
                    candidateScoresPairsVec->end(),
                    result.second.begin(),
                    result.second.end()
                    );
            }
        }
        ERR_RETURN
    }

    e = ErrorUtils::isAboveThreshold(threadCount, 0, ErrorUtilsParam::ExcludeThreshold); ree;
    e = ErrorUtils::isNotEmpty(msScanInfos); ree;

    QVector<QVector<TargetDecoyCandidatePair*>> filteredCandidatesByScanInfo;
    filteredCandidatesByScanInfo.reserve(msScanInfos.size());
    QVector<int> candidateCounts;
    candidateCounts.reserve(msScanInfos.size());
    {
        const SortedMzCandidateIndex mzIndex = buildSortedMzCandidateIndex(*targetDecoyCandidateAllPntrs);
        const FilterCandidatesForMsScanInfoIndexedFunctor filterCandidatesFunctor {
            targetDecoyCandidateAllPntrs,
            &mzIndex,
            &m_pythiaParameters
        };
        QFuture<QVector<TargetDecoyCandidatePair*>> filteredCandidatesFuture = QtConcurrent::mapped(
            msScanInfos,
            filterCandidatesFunctor
            );
        filteredCandidatesFuture.waitForFinished();

        for (int scanInfoIndex = 0; scanInfoIndex < msScanInfos.size(); ++scanInfoIndex) {
            QVector<TargetDecoyCandidatePair*> filteredCandidates
                = filteredCandidatesFuture.resultAt(scanInfoIndex);
            candidateCounts.push_back(filteredCandidates.size());
            filteredCandidatesByScanInfo.push_back(std::move(filteredCandidates));
        }
        filteredCandidatesFuture = QFuture<QVector<TargetDecoyCandidatePair*>>();
    }

    const int totalCandidates = std::accumulate(
        candidateCounts.begin(),
        candidateCounts.end(),
        0
        );
    const int targetChunkSize
        = TargetDecoyCandidatePairScoretronUtils::calculateTargetChunkSize(
            totalCandidates,
            threadCount
            );
    const int minChunkSize
        = TargetDecoyCandidatePairScoretronUtils::calculateMinChunkSize(targetChunkSize);
    const CalculateAdaptiveSliceCountFunctor calculateSliceCountFunctor {
        targetChunkSize,
        minChunkSize
    };
    QFuture<int> adaptiveSliceCountsFuture = QtConcurrent::mapped(
        candidateCounts,
        calculateSliceCountFunctor
        );
    adaptiveSliceCountsFuture.waitForFinished();
    QVector<int> adaptiveSliceCounts;
    adaptiveSliceCounts.reserve(candidateCounts.size());
    for (int scanInfoIndex = 0; scanInfoIndex < candidateCounts.size(); ++scanInfoIndex) {
        adaptiveSliceCounts.push_back(adaptiveSliceCountsFuture.resultAt(scanInfoIndex));
    }
    logAdaptiveChunkingIfVerbose(
        m_pythiaParameters.verbosity,
        "Main scoring chunking",
        threadCount,
        candidateCounts,
        adaptiveSliceCounts
        );

    struct PreparedWindow {
        Err error = eNoError;
        QVector<TargetDecoyPairParallelInput> inputs;
        QSharedPointer<TargetKeyScoringContext> context;
    };
    using ChunkResults = QVector<QPair<Err, QVector<QPair<CandidateScoresTarget, CandidateScoresDecoy>>>>;
    struct ActiveWindow {
        int index = -1;
        QFuture<PreparedWindow> setupFuture;
        bool setupDispatched = false;
        bool scoringDispatched = false;
        QSharedPointer<PreparedWindow> prepared;
        QVector<QFuture<ChunkResults>> scoreFutures;
    };

    const int configuredWindowCap = m_pythiaParameters.maxScoringWindowsInFlight;
    const int windowCap = configuredWindowCap == -1
        ? msScanInfos.size()
        : std::max(1, configuredWindowCap == 0 ? threadCount : configuredWindowCap);

    // This path keeps contexts window-scoped instead of retaining them across calls.
    for (const MsScanInfo &msScanInfo : msScanInfos) {
        m_targetKeyScoringContextCache.remove(msScanInfo.targetKey());
    }

    QVector<int> flatChunkOffsets;
    flatChunkOffsets.reserve(msScanInfos.size());
    int totalChunkCount = 0;
    for (int scanInfoIndex = 0; scanInfoIndex < msScanInfos.size(); ++scanInfoIndex) {
        flatChunkOffsets.push_back(totalChunkCount);
        totalChunkCount += adaptiveSliceCounts.value(scanInfoIndex, 1);
    }
    QVector<ChunkResults> resultsByFlatChunk(totalChunkCount);
    QVector<Err> setupErrors(msScanInfos.size(), eNoError);
    QVector<ActiveWindow> activeWindows;
    activeWindows.reserve(std::min(windowCap, msScanInfos.size()));
    int nextWindowIndex = 0;

    QMutex completionMutex;
    QWaitCondition completionCondition;
    const auto notifyCompletion = [&]() {
        QMutexLocker locker(&completionMutex);
        completionCondition.wakeAll();
    };

    const auto launchWindowSetup = [&](int scanInfoIndex) {
        const MsScanInfo msScanInfo = msScanInfos.at(scanInfoIndex);
        const int candidateSliceCount = adaptiveSliceCounts.value(scanInfoIndex, 1);
        QVector<TargetDecoyCandidatePair*> filteredCandidates
            = std::move(filteredCandidatesByScanInfo[scanInfoIndex]);
        ActiveWindow activeWindow;
        activeWindow.index = scanInfoIndex;
        activeWindow.setupFuture = QtConcurrent::run([&, msScanInfo, candidateSliceCount,
                                                       filteredCandidates = std::move(filteredCandidates),
                                                       notifyCompletion]() mutable {
            PreparedWindow prepared;

            TargetDecoyPairParallelInput baseInput;
            baseInput.topNMs2Ions = topNMS2Ions;
            baseInput.targetKey = msScanInfo.targetKey();
            baseInput.msScanInfo = msScanInfo;
            baseInput.msCalibratomatic = msCalibratomatic;
            baseInput.pythiaParameters = m_pythiaParameters;
            baseInput.scanTimeMinMax = m_scanTimeMinMax;
            baseInput.diaTargetFrame = m_diaTargetFrames.value(baseInput.targetKey);
            baseInput.turboXicMS1 = m_turboXICMS1;
            baseInput.minPeakCount = minPeakCount;
            baseInput.averagineTable = m_averagineTable;
            baseInput.msFrameMS1 = m_msFrameMS1;
            baseInput.weights = weights;
            baseInput.features = features;
            baseInput.useTopNIntegrationsParameter = useTopNIntegrationsParameter;
            baseInput.useAdaptiveIonMobilityCentering = m_useAdaptiveIonMobilityCentering;
            baseInput.msReaderPointerAcc = m_msReaderPointerAcc;
            baseInput.scanNumberVsScanTime = m_scanNumberVsScanTime;
            baseInput.targetDecoyPointers = std::move(filteredCandidates);

            if (!m_msReaderPointerAcc->useLazyLoading()) {
                prepared.error = ErrorUtils::contains(
                    baseInput.targetKey,
                    m_mzTargetKeyVsMsFramePntr
                    );
                if (prepared.error != eNoError) {
                    notifyCompletion();
                    return prepared;
                }
                baseInput.msFrameMzTarget = m_mzTargetKeyVsMsFramePntr.value(baseInput.targetKey);
            }

            prepared.context = QSharedPointer<TargetKeyScoringContext>::create();
            prepared.error = buildTargetKeyScoringContext(baseInput, prepared.context.data());
            if (prepared.error == eNoError) {
                baseInput.targetKeyContext = prepared.context.data();
                prepared.inputs.reserve(candidateSliceCount);
                for (int sliceIndex = 0; sliceIndex < candidateSliceCount; ++sliceIndex) {
                    TargetDecoyPairParallelInput input = baseInput;
                    input.candidateSliceCount = candidateSliceCount;
                    input.candidateSliceIndex = sliceIndex;
                    prepared.inputs.push_back(input);
                }
            }
            notifyCompletion();
            return prepared;
        });
        activeWindows.push_back(activeWindow);
    };

    while (nextWindowIndex < msScanInfos.size() || !activeWindows.isEmpty()) {
        while (nextWindowIndex < msScanInfos.size() && activeWindows.size() < windowCap) {
            launchWindowSetup(nextWindowIndex++);
        }

        bool madeProgress = false;
        for (int activeIndex = activeWindows.size() - 1; activeIndex >= 0; --activeIndex) {
            ActiveWindow &activeWindow = activeWindows[activeIndex];
            if (!activeWindow.setupDispatched && activeWindow.setupFuture.isFinished()) {
                activeWindow.setupDispatched = true;
                activeWindow.prepared = QSharedPointer<PreparedWindow>::create(activeWindow.setupFuture.result());
                setupErrors[activeWindow.index] = activeWindow.prepared->error;
                if (activeWindow.prepared->error == eNoError) {
                    activeWindow.scoreFutures.reserve(activeWindow.prepared->inputs.size());
                    for (const TargetDecoyPairParallelInput &input : activeWindow.prepared->inputs) {
                        const QSharedPointer<PreparedWindow> prepared = activeWindow.prepared;
                        activeWindow.scoreFutures.push_back(QtConcurrent::run([prepared, input, notifyCompletion]() {
                            ChunkResults results = parallelScoreLogic(
                                QVector<TargetDecoyPairParallelInput>{input}
                                );
                            notifyCompletion();
                            return results;
                        }));
                    }
                }
                activeWindow.scoringDispatched = true;
                madeProgress = true;
            }

            if (activeWindow.scoringDispatched) {
                bool allScoresFinished = true;
                for (const auto &scoreFuture : activeWindow.scoreFutures) {
                    if (!scoreFuture.isFinished()) {
                        allScoresFinished = false;
                        break;
                    }
                }
                if (allScoresFinished) {
                    const int flatChunkOffset = flatChunkOffsets.at(activeWindow.index);
                    for (int chunkIndex = 0; chunkIndex < activeWindow.scoreFutures.size(); ++chunkIndex) {
                        resultsByFlatChunk[flatChunkOffset + chunkIndex]
                            = activeWindow.scoreFutures.at(chunkIndex).result();
                    }
                    bool windowScoringSucceeded
                        = setupErrors.at(activeWindow.index) == eNoError
                       && !activeWindow.scoreFutures.isEmpty();
                    for (int chunkIndex = 0;
                         windowScoringSucceeded && chunkIndex < activeWindow.scoreFutures.size();
                         ++chunkIndex) {
                        const ChunkResults &chunkResults
                            = resultsByFlatChunk.at(flatChunkOffset + chunkIndex);
                        for (const auto &result : chunkResults) {
                            if (result.first != eNoError) {
                                windowScoringSucceeded = false;
                                break;
                            }
                        }
                    }
                    if (evictScanPointsOnComplete && windowScoringSucceeded) {
                        const auto targetFrame = m_diaTargetFrames.value(
                            msScanInfos.at(activeWindow.index).targetKey()
                            );
                        for (ScanPoints *scanPoints : targetFrame) {
                            if (scanPoints != nullptr) {
                                ScanPoints().swap(*scanPoints);
                            }
                        }
                    }
                    activeWindows.removeAt(activeIndex);
                    madeProgress = true;
                }
            }
        }

        if (!madeProgress && !activeWindows.isEmpty()) {
            QMutexLocker locker(&completionMutex);
            completionCondition.wait(&completionMutex, 25);
        }
    }

    for (int scanInfoIndex = 0; scanInfoIndex < setupErrors.size(); ++scanInfoIndex) {
        e = setupErrors.at(scanInfoIndex); ree;
    }
    // Match the prior round-robin tranche flattening so score-vector ordering
    // remains stable for downstream consumers.
    size_t totalCandidateScorePairs = 0;
    for (const ChunkResults &chunkResults : resultsByFlatChunk) {
        for (const auto &result : chunkResults) {
            totalCandidateScorePairs += static_cast<size_t>(result.second.size());
        }
    }
    candidateScoresPairsVec->reserve(totalCandidateScorePairs);
    for (int trancheIndex = 0; trancheIndex < threadCount; ++trancheIndex) {
        for (int chunkIndex = trancheIndex; chunkIndex < resultsByFlatChunk.size(); chunkIndex += threadCount) {
            ChunkResults &chunkResults = resultsByFlatChunk[chunkIndex];
            for (auto &result : chunkResults) {
                e = result.first; ree;
                for (int pairIndex = 0; pairIndex < result.second.size(); ++pairIndex) {
                    candidateScoresPairsVec->push_back(std::move(result.second[pairIndex]));
                }
                QVector<QPair<CandidateScoresTarget, CandidateScoresDecoy>>().swap(result.second);
            }
        }
    }

    ERR_RETURN
}

bool TargetDecoyCandidatePairScoretron2::isInit() const {
    return m_pythiaParameters.isValid();
}

void TargetDecoyCandidatePairScoretron2::setUseAdaptiveIonMobilityCentering(
    bool useAdaptiveIonMobilityCentering
    ) {
    m_useAdaptiveIonMobilityCentering = useAdaptiveIonMobilityCentering;
}

Err TargetDecoyCandidatePairScoretron2::buildParallelInput(
        const QVector<Features> &features,
        int topNMS2Ions,
        const QPair<double, double> &scanTimeMinMax,
        const MsCalibratomatic &msCalibratomatic,
        float minPeakCount,
        bool useTopNIntegrationsParameter,
        const QMap<MzTargetKey, TurboXIC*> &mzTargetKeyVsTurboXicPntrs,
        const QVector<float> &weights,
        const QMap<MzTargetKey, QVector<TargetDecoyCandidatePair*>> *mzTargetKeyVsTargetDecoyCandidatePointers,
        QVector<TargetDecoyPairParallelInput> *input
        ) const {

    ERR_INIT

    e = ErrorUtils::isFalse(mzTargetKeyVsTargetDecoyCandidatePointers->isEmpty()); ree;
    e = ErrorUtils::isTrue(m_pythiaParameters.isValid()); ree;
    e = ErrorUtils::isTrue(m_msReaderPointerAcc->ptr->isInit()); ree;
    e = ErrorUtils::isNotEmpty(m_diaTargetFrames); ree;
    // e = ErrorUtils::isNotEmpty(m_ms1ScanNumberVsScanPoints); ree;
    e = ErrorUtils::isNotEmpty(m_mzTargetKeyVsMsFramePntr); ree;
    e = ErrorUtils::isAboveThreshold(minPeakCount, 1.0f, ErrorUtilsParam::ExcludeThreshold); ree;
    e = ErrorUtils::isNotEmpty(features); ree;

    input->reserve(mzTargetKeyVsTargetDecoyCandidatePointers->size());

    QVector<MzTargetKey> mzTargetKeys = mzTargetKeyVsTargetDecoyCandidatePointers->keys().toVector();
    QVector<int> candidateCounts;
    candidateCounts.reserve(mzTargetKeys.size());
    for (const MzTargetKey &mzTargetKey : mzTargetKeys) {
        candidateCounts.push_back(
            mzTargetKeyVsTargetDecoyCandidatePointers->value(mzTargetKey).size()
            );
    }

    const QVector<int> adaptiveSliceCounts
        = TargetDecoyCandidatePairScoretronUtils::calculateAdaptiveSliceCounts(
            candidateCounts,
            m_pythiaParameters.threadCount
            );
    logAdaptiveChunkingIfVerbose(
        m_pythiaParameters.verbosity,
        "Calibration chunking",
        m_pythiaParameters.threadCount,
        candidateCounts,
        adaptiveSliceCounts
        );

    for (int keyIndex = 0; keyIndex < mzTargetKeys.size(); ++keyIndex) {
        const MzTargetKey &mzTargetKey = mzTargetKeys.at(keyIndex);

        const QVector<TargetDecoyCandidatePair*> &tdcpPntrs
                            = mzTargetKeyVsTargetDecoyCandidatePointers->value(mzTargetKey);
        const int candidateSliceCount = adaptiveSliceCounts.value(keyIndex, 1);

        TargetDecoyPairParallelInput tdppi1;
        tdppi1.topNMs2Ions = topNMS2Ions;
        tdppi1.targetKey = mzTargetKey;
        tdppi1.msCalibratomatic = msCalibratomatic;
        tdppi1.pythiaParameters = m_pythiaParameters;
        tdppi1.targetDecoyPointers = tdcpPntrs;
        tdppi1.scanTimeMinMax = scanTimeMinMax;
        tdppi1.diaTargetFrame = m_diaTargetFrames.value(tdppi1.targetKey);
        tdppi1.turboXicMS1 = m_turboXICMS1;
        tdppi1.minPeakCount = minPeakCount;
        tdppi1.averagineTable = m_averagineTable;
        tdppi1.msFrameMS1 = m_msFrameMS1;
        tdppi1.weights = weights;
        tdppi1.features = features;
        tdppi1.useTopNIntegrationsParameter = useTopNIntegrationsParameter;
        tdppi1.useAdaptiveIonMobilityCentering = m_useAdaptiveIonMobilityCentering;
        tdppi1.msReaderPointerAcc = m_msReaderPointerAcc;
        tdppi1.ionMobilityToleranceOverride
            = static_cast<float>(m_pythiaParameters.timsTargetedMs2IonMobilityWindow);
        tdppi1.scanNumberVsScanTime = m_scanNumberVsScanTime;

        if (!m_msReaderPointerAcc->useLazyLoading()) {
            e = ErrorUtils::contains(tdppi1.targetKey, m_mzTargetKeyVsMsFramePntr); ree;
            tdppi1.msFrameMzTarget = m_mzTargetKeyVsMsFramePntr.value(tdppi1.targetKey);
        }

        if (!mzTargetKeyVsTurboXicPntrs.isEmpty()) {
            e = ErrorUtils::contains(tdppi1.targetKey, mzTargetKeyVsTurboXicPntrs); ree;
            tdppi1.turboXicMS2 = mzTargetKeyVsTurboXicPntrs.value(tdppi1.targetKey);
            e = ErrorUtils::contains(tdppi1.targetKey, m_mzTargetKeyVsMsFramePntr); ree;
            tdppi1.msFrameMzTarget = m_mzTargetKeyVsMsFramePntr.value(tdppi1.targetKey);
        }

        for (int sliceIndex = 0; sliceIndex < candidateSliceCount; ++sliceIndex) {
            TargetDecoyPairParallelInput tdppi = tdppi1;
            tdppi.candidateSliceCount = candidateSliceCount;
            tdppi.candidateSliceIndex = sliceIndex;
            input->push_back(tdppi);
        }
    }

    ERR_RETURN
}

Err TargetDecoyCandidatePairScoretron2::buildParallelInput(
        const QVector<Features> &features,
        int topNMS2Ions,
        const QPair<double, double> &scanTimeMinMax,
        const MsCalibratomatic &msCalibratomatic,
        float minPeakCount,
        bool useTopNIntegrationsParameter,
        const QVector<MsScanInfo> &msScanInfos,
        const QVector<float> &weights,
        QVector<TargetDecoyCandidatePair*> *targetDecoyCandidateAllPntrs,
        QVector<TargetDecoyPairParallelInput> *input
        ) const {

    ERR_INIT

    e = ErrorUtils::isFalse(targetDecoyCandidateAllPntrs->isEmpty()); ree;
    e = ErrorUtils::isTrue(m_pythiaParameters.isValid()); ree;
    e = ErrorUtils::isTrue(m_msReaderPointerAcc->ptr->isInit()); ree;
    e = ErrorUtils::isNotEmpty(m_diaTargetFrames); ree;

	if (m_msFrameMS1) {
		e = ErrorUtils::isTrue(m_msFrameMS1->isValid()); ree;
	}

    e = ErrorUtils::isNotEmpty(m_mzTargetKeyVsMsFramePntr); ree;
    e = ErrorUtils::isNotEmpty(features); ree;
    e = ErrorUtils::isAboveThreshold(minPeakCount, 1.0f, ErrorUtilsParam::ExcludeThreshold); ree;

    QVector<QVector<TargetDecoyCandidatePair*>> filteredCandidatesByScanInfo;
    filteredCandidatesByScanInfo.reserve(msScanInfos.size());
    QVector<int> candidateCounts;
    candidateCounts.reserve(msScanInfos.size());
    {
        const SortedMzCandidateIndex mzIndex = buildSortedMzCandidateIndex(*targetDecoyCandidateAllPntrs);
        const FilterCandidatesForMsScanInfoIndexedFunctor filterCandidatesForMsScanInfoFunctor {
            targetDecoyCandidateAllPntrs,
            &mzIndex,
            &m_pythiaParameters
        };
        QFuture<QVector<TargetDecoyCandidatePair*>> filteredCandidatesFuture = QtConcurrent::mapped(
            msScanInfos,
            filterCandidatesForMsScanInfoFunctor
            );
        filteredCandidatesFuture.waitForFinished();

        for (int scanInfoIndex = 0; scanInfoIndex < msScanInfos.size(); ++scanInfoIndex) {
            QVector<TargetDecoyCandidatePair*> filteredCandidates
                = filteredCandidatesFuture.resultAt(scanInfoIndex);
            candidateCounts.push_back(filteredCandidates.size());
            filteredCandidatesByScanInfo.push_back(std::move(filteredCandidates));
        }
        filteredCandidatesFuture = QFuture<QVector<TargetDecoyCandidatePair*>>();
    }

    const QVector<int> adaptiveSliceCounts
        = TargetDecoyCandidatePairScoretronUtils::calculateAdaptiveSliceCounts(
            candidateCounts,
            m_pythiaParameters.threadCount
            );
    logAdaptiveChunkingIfVerbose(
        m_pythiaParameters.verbosity,
        "Main scoring chunking",
        m_pythiaParameters.threadCount,
        candidateCounts,
        adaptiveSliceCounts
        );

    for (int scanInfoIndex = 0; scanInfoIndex < msScanInfos.size(); ++scanInfoIndex) {
        const MsScanInfo &msi = msScanInfos.at(scanInfoIndex);
        const int candidateSliceCount = adaptiveSliceCounts.value(scanInfoIndex, 1);

        TargetDecoyPairParallelInput tdppi1;
        tdppi1.topNMs2Ions = topNMS2Ions;
        tdppi1.targetKey = msi.targetKey();
        tdppi1.msScanInfo = msi;
        tdppi1.msCalibratomatic = msCalibratomatic;
        tdppi1.pythiaParameters = m_pythiaParameters;
        tdppi1.scanTimeMinMax = scanTimeMinMax;
        tdppi1.diaTargetFrame = m_diaTargetFrames.value(tdppi1.targetKey);
        tdppi1.turboXicMS1 = m_turboXICMS1;
        tdppi1.minPeakCount = minPeakCount;
        tdppi1.averagineTable = m_averagineTable;
        tdppi1.msFrameMS1 = m_msFrameMS1;
        tdppi1.weights = weights;
        tdppi1.features = features;
        tdppi1.useTopNIntegrationsParameter = useTopNIntegrationsParameter;
        tdppi1.useAdaptiveIonMobilityCentering = m_useAdaptiveIonMobilityCentering;
        tdppi1.msReaderPointerAcc = m_msReaderPointerAcc;
        tdppi1.scanNumberVsScanTime = m_scanNumberVsScanTime;
        tdppi1.targetDecoyPointers = filteredCandidatesByScanInfo.at(scanInfoIndex);

        if (!m_msReaderPointerAcc->useLazyLoading()) {
            e = ErrorUtils::contains(tdppi1.targetKey, m_mzTargetKeyVsMsFramePntr); ree;
            tdppi1.msFrameMzTarget = m_mzTargetKeyVsMsFramePntr.value(tdppi1.targetKey);
        }

        for (int sliceIndex = 0; sliceIndex < candidateSliceCount; ++sliceIndex) {
            TargetDecoyPairParallelInput tdppi = tdppi1;
            tdppi.candidateSliceCount = candidateSliceCount;
            tdppi.candidateSliceIndex = sliceIndex;
            input->push_back(tdppi);
        }
    }

    ERR_RETURN
}

Err TargetDecoyCandidatePairScoretron2::setPythiaParameters(const PythiaParameters &pythiaParameters) {
    ERR_INIT
    e = ErrorUtils::isTrue(pythiaParameters.isValid()); ree;
    m_pythiaParameters = pythiaParameters;
    ERR_RETURN
}
