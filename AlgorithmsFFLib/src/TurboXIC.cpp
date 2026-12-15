//
// Created by anichols on 12/18/22.
//

#include "TurboXIC.h"

#include "ErrorUtils.h"
#include "ParallelUtils.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <vector>

class Q_DECL_HIDDEN TurboXIC::Private
{
public:

    Private() = default;
    ~Private() = default;

    Err init(const QMap<ScanNumber, ScanPoints*> &scanNumberVsScanPoints);

    Err init(QMap<ScanNumber, ScanPoints*> *scanNumberVsScanPoints);

    void extractPointsXIC(
            float mzMin,
            float mzMax,
            bool restrictScans,
            ScanNumber scanNumberMin,
            ScanNumber scanNumberMax,
            bool includeEndpoints,
            XICPoints *xicPoints
    ) const;

    Err getRTreeLimits(
            float *mzMin,
            float *mzMax
            ) const;

    bool isInit() const;

private:

    struct PackedPoint {
        float mz;
        float intensity;
        ScanNumber scan;
    };

    std::vector<float> m_mz;
    std::vector<float> m_intensity;
    std::vector<ScanNumber> m_scan;
    std::vector<uint32_t> m_bucketOffsets;
    float m_baseMz = 0.0f;
    float m_bucketScale = 0.0f;
    int m_numBuckets = 0;

    void buildFromMap(const QMap<ScanNumber, ScanPoints*> &scanNumberVsScanPoints);
};

void TurboXIC::Private::buildFromMap(const QMap<ScanNumber, ScanPoints*> &scanNumberVsScanPoints) {
    size_t scanPointsCount = 0;
    for (auto it = scanNumberVsScanPoints.constBegin(); it != scanNumberVsScanPoints.constEnd(); ++it) {
        if (it.value() != nullptr) {
            scanPointsCount += static_cast<size_t>(it.value()->size());
        }
    }

    if (scanPointsCount == 0) {
        m_mz.clear();
        m_intensity.clear();
        m_scan.clear();
        m_bucketOffsets.clear();
        m_numBuckets = 0;
        return;
    }

    std::vector<PackedPoint> tmp(scanPointsCount);
    size_t writeIdx = 0;
    for (auto it = scanNumberVsScanPoints.constBegin(); it != scanNumberVsScanPoints.constEnd(); ++it) {
        const ScanNumber scanNumber = it.key();
        const ScanPoints *scanPoints = it.value();
        if (scanPoints == nullptr) {
            continue;
        }
        const ScanPoint *pts = scanPoints->constData();
        const int nPts = scanPoints->size();
        for (int i = 0; i < nPts; ++i) {
            tmp[writeIdx++] = PackedPoint{pts[i].x(), pts[i].y(), scanNumber};
        }
    }

    const auto cmp = [](const PackedPoint &l, const PackedPoint &r) {
        return (l.mz < r.mz) || (l.mz == r.mz && l.scan < r.scan);
    };
    if (scanPointsCount >= 262144
        && QThreadPool::globalInstance()->activeThreadCount() == 0) {
        ParallelUtils::parallelSort(tmp.begin(), tmp.end(), cmp);
    } else {
        std::sort(tmp.begin(), tmp.end(), cmp);
    }

    m_mz.resize(scanPointsCount);
    m_intensity.resize(scanPointsCount);
    m_scan.resize(scanPointsCount);

    float *mzDst = m_mz.data();
    float *intDst = m_intensity.data();
    ScanNumber *scanDst = m_scan.data();
    for (size_t i = 0; i < scanPointsCount; ++i) {
        mzDst[i] = tmp[i].mz;
        intDst[i] = tmp[i].intensity;
        scanDst[i] = tmp[i].scan;
    }
    std::vector<PackedPoint>().swap(tmp);

    // Build compact O(1) bucket directory (up to 16 buckets/Th, capped at 65536 buckets = 256 KB)
    m_baseMz = mzDst[0];
    const float span = std::max(0.0f, mzDst[scanPointsCount - 1] - m_baseMz);
    m_bucketScale = (span > 0.0f) ? std::min(16.0f, 65534.0f / span) : 0.0f;
    m_numBuckets = (m_bucketScale > 0.0f)
        ? (static_cast<int>(span * m_bucketScale) + 1)
        : 1;

    m_bucketOffsets.assign(static_cast<size_t>(m_numBuckets + 1), 0u);
    if (m_numBuckets == 1) {
        m_bucketOffsets[1] = static_cast<uint32_t>(scanPointsCount);
    } else {
        const float baseMz = m_baseMz;
        const float scale = m_bucketScale;
        const int maxB = m_numBuckets - 1;
        for (size_t i = 0; i < scanPointsCount; ++i) {
            int b = static_cast<int>((mzDst[i] - baseMz) * scale);
            if (b < 0) b = 0;
            else if (b > maxB) b = maxB;
            ++m_bucketOffsets[static_cast<size_t>(b + 1)];
        }
        for (int b = 1; b <= m_numBuckets; ++b) {
            m_bucketOffsets[static_cast<size_t>(b)] += m_bucketOffsets[static_cast<size_t>(b - 1)];
        }
    }
}

Err TurboXIC::Private::init(const QMap<ScanNumber, ScanPoints*> &scanNumberVsScanPoints) {
    ERR_INIT
    e = ErrorUtils::isNotEmpty(scanNumberVsScanPoints); ree;
    buildFromMap(scanNumberVsScanPoints);
    ERR_RETURN
}

Err TurboXIC::Private::init(QMap<ScanNumber, ScanPoints*> *scanNumberVsScanPoints) {
    ERR_INIT
    e = ErrorUtils::isNotEmpty(*scanNumberVsScanPoints); ree;
    buildFromMap(*scanNumberVsScanPoints);
    ERR_RETURN
}

void TurboXIC::Private::extractPointsXIC(
        float mzMin,
        float mzMax,
        bool restrictScans,
        ScanNumber scanNumberMin,
        ScanNumber scanNumberMax,
        bool includeEndpoints,
        XICPoints *xicPoints
) const {
    xicPoints->clear();
    if (m_mz.empty() || !(mzMin <= mzMax)) {
        return;
    }

    const float *mzData = m_mz.data();
    const size_t n = m_mz.size();
    if (mzMax < mzData[0] || mzMin > mzData[n - 1]) {
        return;
    }

    size_t searchBegin = 0;
    size_t searchEnd = n;
    if (m_numBuckets > 1) {
        const float cMin = std::max(mzMin, mzData[0]);
        const float cMax = std::min(mzMax, mzData[n - 1]);
        int b0 = static_cast<int>((cMin - m_baseMz) * m_bucketScale) - 1;
        int b1 = static_cast<int>((cMax - m_baseMz) * m_bucketScale) + 1;
        if (b0 < 0) b0 = 0;
        if (b1 >= m_numBuckets) b1 = m_numBuckets - 1;
        searchBegin = static_cast<size_t>(m_bucketOffsets[static_cast<size_t>(b0)]);
        searchEnd = static_cast<size_t>(m_bucketOffsets[static_cast<size_t>(b1 + 1)]);
        if (searchBegin >= searchEnd) {
            return;
        }
    }

    const float *loPtr = std::lower_bound(mzData + searchBegin, mzData + searchEnd, mzMin);
    const size_t lo = static_cast<size_t>(loPtr - mzData);
    if (lo >= searchEnd || mzData[lo] > mzMax) {
        return;
    }
    const float *hiPtr = std::upper_bound(mzData + lo + 1, mzData + searchEnd, mzMax);
    const size_t hi = static_cast<size_t>(hiPtr - mzData);

    const float *intData = m_intensity.data();
    const ScanNumber *scanData = m_scan.data();

    if (!restrictScans) {
        const size_t count = hi - lo;
        xicPoints->resize(count);
        XICPoint *dst = xicPoints->data();
        for (size_t k = 0; k < count; ++k) {
            const size_t idx = lo + k;
            dst[k] = XICPoint{mzData[idx], intData[idx], scanData[idx], -1};
        }
    } else if (includeEndpoints) {
        if (scanNumberMax < scanNumberMin) {
            return;
        }
        for (size_t idx = lo; idx < hi; ++idx) {
            const ScanNumber s = scanData[idx];
            if (scanNumberMin <= s && s <= scanNumberMax) {
                xicPoints->push_back(XICPoint{mzData[idx], intData[idx], s, -1});
            }
        }
    } else {
        if (scanNumberMax <= scanNumberMin + 1) {
            return;
        }
        for (size_t idx = lo; idx < hi; ++idx) {
            const ScanNumber s = scanData[idx];
            if (scanNumberMin < s && s < scanNumberMax) {
                xicPoints->push_back(XICPoint{mzData[idx], intData[idx], s, -1});
            }
        }
    }
}

Err TurboXIC::Private::getRTreeLimits(
        float *mzMin,
        float *mzMax
        ) const {

    ERR_INIT

    e = ErrorUtils::isFalse(m_mz.empty()); ree

    *mzMin = m_mz.front();
    *mzMax = m_mz.back();

    ERR_RETURN
}

bool TurboXIC::Private::isInit() const {
    return !m_mz.empty();
}

///////////////////////////////////////////////////////////////////////////////////////////
//END PRIVATE
///////////////////////////////////////////////////////////////////////////////////////////


TurboXIC::TurboXIC() : d_ptr(QScopedPointer<Private>(new Private)) {}

TurboXIC::~TurboXIC() {
}


Err TurboXIC::init(const QMap<ScanNumber, ScanPoints*> &scanNumberVsScanPoints) const {
    ERR_INIT
    e = d_ptr->init(scanNumberVsScanPoints); ree;
    ERR_RETURN
}

Err TurboXIC::init(QMap<ScanNumber, ScanPoints*> *scanNumberVsScanPoints) const {
    ERR_INIT
    e = d_ptr->init(scanNumberVsScanPoints); ree;
    ERR_RETURN
}

void TurboXIC::extractPointsXIC(
        float mzMin,
        float mzMax,
        XICPoints *xicPoints
) const {
    d_ptr->extractPointsXIC(
            mzMin,
            mzMax,
            false,
            0,
            0,
            true,
            xicPoints
    );
}

XICPoints TurboXIC::extractPointsXIC(
        float mzMin,
        float mzMax
) const {
    XICPoints xicPoints;
    d_ptr->extractPointsXIC(
            mzMin,
            mzMax,
            false,
            0,
            0,
            true,
            &xicPoints
    );
    return xicPoints;
}

void TurboXIC::extractPointsXIC(
        float mzMin,
        float mzMax,
        ScanNumber scanNumberMin,
        ScanNumber scanNumberMax,
        bool includeEndpoints,
        XICPoints *xicPoints
) const {
    d_ptr->extractPointsXIC(
        mzMin, mzMax, true, scanNumberMin, scanNumberMax, includeEndpoints, xicPoints);
}

XICPoints TurboXIC::extractPointsXIC(
        float mzMin, float mzMax, ScanNumber scanNumberMin,
        ScanNumber scanNumberMax, bool includeEndpoints) const {
    XICPoints xicPoints;
    d_ptr->extractPointsXIC(
        mzMin, mzMax, true, scanNumberMin, scanNumberMax, includeEndpoints, &xicPoints);
    return xicPoints;
}

Err TurboXIC::getRTreeLimits(
        float *mzMin,
        float *mzMax
        ) const {
    ERR_INIT

    e = d_ptr->getRTreeLimits(
            mzMin,
            mzMax
            ); ree

    ERR_RETURN
}

bool TurboXIC::isInit() {
    return d_ptr->isInit();
}

void TurboXIC::filterXICPointsByScanNumber(
    ScanNumber scanNumberMin,
    ScanNumber scanNumberMax,
    XICPoints* xicPoints
    ) {

    const auto terminatorLogic = [scanNumberMin, scanNumberMax](const XICPoint &p) {
        return !(scanNumberMin <= p.scanNumber && p.scanNumber <= scanNumberMax);
    };

    const auto terminator = std::remove_if(xicPoints->begin(), xicPoints->end(), terminatorLogic);

    xicPoints->erase(terminator, xicPoints->end());
}
