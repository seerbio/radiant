//
// Created by anichols on 8/24/23.
//

#include "XYMappermatic.h"

#include "ErrorUtils.h"

#include "Eigen/Dense"
#include "Eigen/Sparse"

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <limits>
#include <vector>

XYMappermatic::XYMappermatic()
: m_segments(0)
, m_xSegments(20)
, m_minXPredBin(20)
{}


Err XYMappermatic::init(const QVector<QPair<XVal, YVal>> &_data) {

    ERR_INIT

    e = ErrorUtils::isNotEmpty(_data); ree;

    QVector<QPair<XVal, YVal>> data = _data;

    const auto sortLogicXAsc
            = [](const QPair<XVal , YVal> &l, const QPair<double, double> &r){return l.first < r.first;};

    std::sort(data.begin(), data.end(), sortLogicXAsc);

    m_segments = std::min(
            m_xSegments,
            static_cast<int>(std::max(1.0, 2.0 * sqrt(data.size() / static_cast<double>(m_minXPredBin))))
    );

    e = mapXtoY(data); ree;

    ERR_RETURN
}

Err XYMappermatic::init(const QString &iRTRecalibrationFilePath) {

    ERR_INIT

    e = ErrorUtils::fileExists(iRTRecalibrationFilePath); ree;

    QVector<XYMappermaticRow> xyMappermaticRows;
    e  = CSVReader::read(
            iRTRecalibrationFilePath,
            S_GLOBAL_SETTINGS.COMMA,
            &xyMappermaticRows
    ); ree;

    qDebug() << xyMappermaticRows.size() << "X Rows";

    const auto insertLogic
        = [](const XYMappermaticRow &r){return QPair<double, double>(r.x, r.y);};

    QVector<QPair<XVal, YVal>> data;
    data.reserve(xyMappermaticRows.size());
    std::transform(
            xyMappermaticRows.begin(),
            xyMappermaticRows.end(),
            std::back_inserter(data),
            insertLogic
            );

    e = init(data); ree;

    ERR_RETURN
}

Err XYMappermatic::setBinning(int val) {

    ERR_INIT

    e = ErrorUtils::isAboveThreshold(val, 1, ErrorUtilsParam::IncludeThreshold); ree;

    m_xSegments = val;
    m_minXPredBin = val;

    ERR_RETURN
}


namespace {

    Err pavaPchipSpline(
            const QVector<QPair<XVal , YVal>> &data,
            int segments,
            QVector<double> *coeffs,
            QVector<double> *points
            ) {

        ERR_INIT

        e = ErrorUtils::isNotEmpty(data); ree;

        const int dataSize = data.size();
        if (dataSize == 1) {
            points->resize(1);
            coeffs->resize(2);
            (*points)[0] = data[0].first;
            (*coeffs)[0] = data[0].second;
            (*coeffs)[1] = 0.0;
            ERR_RETURN
        }

        const int numBins = std::max(1, std::min(segments, dataSize / 2));
        struct Bin {
            double x;
            double y;
            double w;
        };
        std::vector<Bin> bins;
        bins.reserve(static_cast<std::size_t>(numBins + 2));

        std::vector<std::pair<int, int>> binRanges;
        binRanges.reserve(static_cast<std::size_t>(numBins + 8));
        for (int b = 0; b < numBins; ++b) {
            const int start = static_cast<int>((static_cast<long long>(b) * dataSize) / numBins);
            const int end = static_cast<int>((static_cast<long long>(b + 1) * dataSize) / numBins);
            if (end <= start) continue;
            // Split first and last bins at ~30%/70% when large enough so boundary knots
            // track true gradient-end plateaus without gradient-specific parameters.
            if (b == 0 && (end - start) >= 20) {
                const int split = start + std::max(5, (end - start) / 3);
                binRanges.emplace_back(start, split);
                binRanges.emplace_back(split, end);
            } else if (b == numBins - 1 && (end - start) >= 20) {
                const int split = end - std::max(5, (end - start) / 3);
                binRanges.emplace_back(start, split);
                binRanges.emplace_back(split, end);
            } else {
                binRanges.emplace_back(start, end);
            }
        }

        // Subdivide x-sparse bins (e.g. high-IM Bruker tail) so spline knots track
        // curvature across wide x-spans without changing dense interior regions.
        const double totalXSpan = data.back().first - data.front().first;
        if (totalXSpan > 0.0 && numBins > 1) {
            const double avgBinSpan = totalXSpan / static_cast<double>(numBins);
            constexpr int minSubBinPts = 6;
            constexpr int maxDepth = 3;
            std::vector<std::pair<int, int>> refined;
            refined.reserve(binRanges.size() + 8);
            std::function<void(int, int, int)> subdivide = [&](int s, int eIdx, int depth) {
                const int cnt = eIdx - s;
                const double span = data[eIdx - 1].first - data[s].first;
                if (depth >= maxDepth || cnt < 2 * minSubBinPts || span <= 2.0 * avgBinSpan) {
                    refined.emplace_back(s, eIdx);
                    return;
                }
                const double midX = 0.5 * (data[s].first + data[eIdx - 1].first);
                int split = s + minSubBinPts;
                while (split < eIdx - minSubBinPts && data[split].first < midX) {
                    ++split;
                }
                if (split <= s + minSubBinPts - 1 || split >= eIdx - minSubBinPts + 1) {
                    split = s + cnt / 2;
                }
                subdivide(s, split, depth + 1);
                subdivide(split, eIdx, depth + 1);
            };
            for (const auto &rg : binRanges) {
                subdivide(rg.first, rg.second, 0);
            }
            binRanges.swap(refined);
        }

        std::vector<double> tmpX;
        std::vector<double> tmpY;
        for (const auto &rg : binRanges) {
            const int start = rg.first;
            const int end = rg.second;
            if (end <= start) continue;
            tmpX.clear();
            tmpY.clear();
            tmpX.reserve(static_cast<std::size_t>(end - start));
            tmpY.reserve(static_cast<std::size_t>(end - start));
            for (int idx = start; idx < end; ++idx) {
                tmpX.push_back(data[idx].first);
                tmpY.push_back(data[idx].second);
            }
            const std::size_t mid = tmpY.size() / 2;
            std::nth_element(tmpX.begin(), tmpX.begin() + static_cast<std::ptrdiff_t>(mid), tmpX.end());
            std::nth_element(tmpY.begin(), tmpY.begin() + static_cast<std::ptrdiff_t>(mid), tmpY.end());
            const double mx = tmpX[mid];
            const double my = tmpY[mid];
            const double w = static_cast<double>(end - start);
            if (!bins.empty() && mx <= bins.back().x + 1e-12) {
                const double wTot = bins.back().w + w;
                bins.back().x = (bins.back().x * bins.back().w + mx * w) / wTot;
                bins.back().y = (bins.back().y * bins.back().w + my * w) / wTot;
                bins.back().w = wTot;
            } else {
                bins.push_back({mx, my, w});
            }
        }

        // Weighted Pool Adjacent Violators Algorithm (PAVA) for monotone non-decreasing y(x)
        struct PavaBlock {
            double sumW;
            double sumWX;
            double sumWY;
        };
        std::vector<PavaBlock> pava;
        pava.reserve(bins.size());
        for (const Bin &b : bins) {
            pava.push_back({b.w, b.w * b.x, b.w * b.y});
            while (pava.size() >= 2) {
                const auto &last = pava.back();
                const auto &prev = pava[pava.size() - 2];
                if ((prev.sumWY / prev.sumW) > (last.sumWY / last.sumW)) {
                    PavaBlock merged{
                        prev.sumW + last.sumW,
                        prev.sumWX + last.sumWX,
                        prev.sumWY + last.sumWY,
                    };
                    pava.pop_back();
                    pava.back() = merged;
                } else {
                    break;
                }
            }
        }

        std::vector<double> px;
        std::vector<double> py;
        px.reserve(pava.size());
        py.reserve(pava.size());
        for (const PavaBlock &blk : pava) {
            const double bx = blk.sumWX / blk.sumW;
            const double by = blk.sumWY / blk.sumW;
            if (!px.empty() && bx <= px.back() + 1e-12) {
                py.back() = std::max(py.back(), by);
            } else {
                px.push_back(bx);
                py.push_back(by);
            }
        }

        const int m = static_cast<int>(px.size());
        if (m == 1) {
            points->resize(1);
            coeffs->resize(2);
            (*points)[0] = px[0];
            (*coeffs)[0] = py[0];
            (*coeffs)[1] = 0.0;
            ERR_RETURN
        }

        // Fritsch-Carlson Monotone PCHIP derivatives
        std::vector<double> h(static_cast<std::size_t>(m - 1));
        std::vector<double> delta(static_cast<std::size_t>(m - 1));
        for (int k = 0; k < m - 1; ++k) {
            h[static_cast<std::size_t>(k)] = px[static_cast<std::size_t>(k + 1)] - px[static_cast<std::size_t>(k)];
            delta[static_cast<std::size_t>(k)] = std::max(
                0.0,
                (py[static_cast<std::size_t>(k + 1)] - py[static_cast<std::size_t>(k)])
                    / h[static_cast<std::size_t>(k)]);
        }

        std::vector<double> deriv(static_cast<std::size_t>(m), 0.0);
        for (int k = 1; k < m - 1; ++k) {
            const double dPrev = delta[static_cast<std::size_t>(k - 1)];
            const double dCurr = delta[static_cast<std::size_t>(k)];
            if (dPrev <= 0.0 || dCurr <= 0.0) {
                deriv[static_cast<std::size_t>(k)] = 0.0;
            } else {
                const double hPrev = h[static_cast<std::size_t>(k - 1)];
                const double hCurr = h[static_cast<std::size_t>(k)];
                const double w1 = 2.0 * hCurr + hPrev;
                const double w2 = hCurr + 2.0 * hPrev;
                deriv[static_cast<std::size_t>(k)] = (w1 + w2) / (w1 / dPrev + w2 / dCurr);
            }
        }

        if (m == 2) {
            deriv[0] = delta[0];
            deriv[1] = delta[0];
        } else {
            const double d0 = ((2.0 * h[0] + h[1]) * delta[0] - h[0] * delta[1]) / (h[0] + h[1]);
            if (delta[0] <= 0.0) {
                deriv[0] = 0.0;
            } else {
                deriv[0] = std::clamp(d0, 0.1 * delta[0], 3.0 * delta[0]);
            }

            const std::size_t last = static_cast<std::size_t>(m - 2);
            const double dm = ((2.0 * h[last] + h[last - 1]) * delta[last] - h[last] * delta[last - 1])
                / (h[last] + h[last - 1]);
            if (delta[last] <= 0.0) {
                deriv[static_cast<std::size_t>(m - 1)] = 0.0;
            } else {
                deriv[static_cast<std::size_t>(m - 1)] = std::clamp(dm, 0.1 * delta[last], 3.0 * delta[last]);
            }
        }

        points->resize(m);
        coeffs->resize(2 * m);
        for (int k = 0; k < m; ++k) {
            (*points)[k] = px[static_cast<std::size_t>(k)];
            (*coeffs)[2 * k] = py[static_cast<std::size_t>(k)];
            (*coeffs)[2 * k + 1] = deriv[static_cast<std::size_t>(k)];
        }

        ERR_RETURN
    }

    Err sparseQrSpline(
            const QVector<QPair<XVal , YVal>> &data,
            int segments,
            QVector<double> *coeffs,
            QVector<double> *points
            ) {

        ERR_INIT

        e = ErrorUtils::isNotEmpty(data); ree;

        double w;

        int i;
        int k;
        int m;
        const int dataSize = data.size();

        using Triplet = Eigen::Triplet<double>;
        std::vector<Triplet> TrL;

        QVector<double> rtp;
        QVector<double> rte;
        QVector<double> rts;

        rtp.resize(dataSize);
        rte.resize(dataSize);

        m = segments;

        coeffs->resize(2 * m);

        rts.resize(m + 1);
        points->resize(m);

        for (i = 0; i < dataSize; i++) {
            rtp[i] = data[i].second;
            rte[i] = data[i].first;
        }

        e = ErrorUtils::isNotEqual(m, 0); ree
        const double split = (static_cast<double >(dataSize - 1)) / static_cast<double>(m);

        for (i = 0; i < m; i++) {
            rts[i] = rte[std::min(static_cast<int>(split * i), dataSize - 1)];
            rts[m] = rte[dataSize - 1];
        }

        for (i = 0; i < m; i++) {
            (*points)[i] = 0.5 * (rts[i] + rts[i + 1]);
        }

        for (i = 1; i < m; i++) {
            if (points->at(i) - points->at(i - 1) < std::numeric_limits<double>::min()) {
                for (k = i - 1; k < m - 1; k++) {
                    (*points)[k] = points->at(k + 1);
                }
                m--;
            }
        }
        points->resize(m);
        coeffs->resize(2 * m);

        TrL.clear();

        for (i = k = 0; i < dataSize; i++) {
            double x = rte[i];

            if (!k && x <= points->at(0)) {

                TrL.emplace_back(i, 0, 1.0);
                TrL.emplace_back(i, 1, static_cast<double>(x - points->at(0)));
            }
            else {
                for (; k < m && points->at(k) < x; k++);
                if (k == m) {
                    TrL.emplace_back(i, (k - 1) * 2, 1.0);
                    TrL.emplace_back(i, (k - 1) * 2 + 1, static_cast<double>(x - points->at(k - 1)));
                }
                else {

                    w = points->at(k) - points->at(k - 1);
                    e = ErrorUtils::isFalse(MathUtils::tZero(w)); ree

                    const double u = (x - points->at(k - 1)) / w;
                    const double v = u - 1.0;

                    TrL.emplace_back(i, (k - 1) * 2, static_cast<double>((1.0 + 2.0 * u) * std::pow(v, 2)));
                    TrL.emplace_back(i, (k - 1) * 2 + 1, static_cast<double>(w * u * std::pow(v, 2)));
                    TrL.emplace_back(i, k * 2, static_cast<double>(std::pow(u, 2) * (1.0 - 2.0 * v)));
                    TrL.emplace_back(i, k * 2 + 1, static_cast<double>(w * std::pow(u, 2) * v));
                }
            }
        }

        const Eigen::VectorXd B = Eigen::Map<Eigen::VectorXd, Eigen::Unaligned>(rtp.data(), rtp.size());

        Eigen::SparseMatrix<double, Eigen::RowMajor> A(dataSize, coeffs->size());
        for (const Triplet &t : TrL) {

            const bool coorIsOutOfRange = t.row() >= dataSize || t.col() >= coeffs->size() || t.row() < 0 || t.col() < 0;
            if (coorIsOutOfRange) {
                qDebug() << t.row() << t.col() << dataSize << coeffs->size() << "OOR Error";
            }

            e = ErrorUtils::isFalse(coorIsOutOfRange); ree;
            A.coeffRef(t.row(), t.col()) = t.value();
        }

        Eigen::SparseQR <Eigen::SparseMatrix<double>, Eigen::COLAMDOrdering<int> > SQR;
        SQR.compute(A);
        if (SQR.info() != Eigen::Success) {
            rrr(eValueError);
        }

        const auto X = SQR.solve(B);
        if (SQR.info() != Eigen::Success) {
            rrr(eValueError);
        }

        for (i = 0; i < coeffs->size(); i++) {
            (*coeffs)[i] = X(i);
        }

        ERR_RETURN
    }

    Err calcSpline(
            const QVector<double> &coeff,
            const QVector<double> &points,
            double x,
            double *y
            ) {

        ERR_INIT

        e = ErrorUtils::isNotEmpty(coeff); ree;
        e = ErrorUtils::isNotEmpty(points); ree;

        double r = 0.0;
        int m = points.size();

        if (x <= points.at(0)) {
            r += coeff.at(0);
            r += coeff.at(1) * (x - points.at(0));
            *y = r;
            ERR_RETURN
        }
        else if (x >= points.at(m - 1)) {
            r += coeff.at((m - 1) * 2);
            r += coeff.at((m - 1) * 2 + 1) * (x - points.at(m - 1));
            *y = r;
            ERR_RETURN
        }

        int low = 0;
        int k = m - 1;
        while (k > low + 1) {
            int middle = (low + k) / 2;
            if (x < points.at(middle)) {
                k = middle;
            }
            else {
                low = middle;
            }
        }

        const double w = points.at(k) - points.at(k - 1);
        e = ErrorUtils::isFalse(MathUtils::tZero(w)); ree;

        const double u = (x - points.at(k - 1)) / w;
        const double v = u - 1.0;
        r += coeff.at((k - 1) * 2) * (1.0 + 2.0 * u) * std::pow(v, 2);
        r += coeff.at((k - 1) * 2 + 1) * w * u * std::pow(v, 2);

        r += coeff.at(k * 2) * std::pow(u, 2) * (1.0 - 2.0 * v);
        r += coeff.at(k * 2 + 1) * w * std::pow(u, 2) * v;

        *y = r;
        ERR_RETURN
    }

    bool isMonotoneSpline(
            const QVector<double> &coeffs,
            const QVector<double> &points
            ) {

        const int m = points.size();
        if (m < 1 || coeffs.size() != 2 * m) {
            return false;
        }
        for (int i = 0; i < coeffs.size(); ++i) {
            if (!std::isfinite(coeffs.at(i))) {
                return false;
            }
        }
        for (int i = 0; i < m; ++i) {
            if (!std::isfinite(points.at(i))) {
                return false;
            }
            if (i > 0 && points.at(i) <= points.at(i - 1)) {
                return false;
            }
        }
        if (coeffs.at(1) < 0.0 || coeffs.at((m - 1) * 2 + 1) < 0.0) {
            return false;
        }
        // Exact analytic cubic Hermite monotonicity check on every knot interval [x0, x1].
        // On u in [0, 1], p'(u) = a*u^2 + b*u + c with p'(0) = h*d0 >= 0 and p'(1) = h*d1 >= 0.
        for (int k = 1; k < m; ++k) {
            const double h = points.at(k) - points.at(k - 1);
            const double y0 = coeffs.at((k - 1) * 2);
            const double d0 = coeffs.at((k - 1) * 2 + 1);
            const double y1 = coeffs.at(k * 2);
            const double d1 = coeffs.at(k * 2 + 1);
            if (d0 < 0.0 || d1 < 0.0 || y1 < y0 - 1e-6) {
                return false;
            }
            const double a = 6.0 * (y0 - y1) + 3.0 * h * (d0 + d1);
            const double b = 6.0 * (y1 - y0) - 2.0 * h * (2.0 * d0 + d1);
            const double c = h * d0;
            if (a > 1e-12) {
                const double uMin = -b / (2.0 * a);
                if (uMin > 0.0 && uMin < 1.0) {
                    const double pPrimeMin = c - (b * b) / (4.0 * a);
                    if (pPrimeMin < -1e-6 * h) {
                        return false;
                    }
                }
            }
        }
        return true;
    }

}//namespace
Err XYMappermatic::mapXtoY(const QVector<QPair<XVal, YVal>> &data) {

    ERR_INIT

    const int minDataPoints = 3;
    e = ErrorUtils::isAboveThreshold(
            data.size(),
            minDataPoints,
            ErrorUtilsParam::IncludeThreshold
            ); ree;

    // Step 1: Fit guaranteed-monotone PAVA+PCHIP baseline
    QVector<double> pavaCoeffs;
    QVector<double> pavaPoints;
    e = pavaPchipSpline(data, m_segments, &pavaCoeffs, &pavaPoints); ree;

    if (data.size() < minDataPoints) {
        m_coeffs = std::move(pavaCoeffs);
        m_points = std::move(pavaPoints);
        ERR_RETURN
    }

    // Step 2: Prune gross RT/IM outliers against the monotone PAVA curve before SparseQR
    double minY = data.front().second;
    double maxY = data.front().second;
    std::vector<double> absRes;
    absRes.reserve(static_cast<std::size_t>(data.size()));
    for (const QPair<XVal, YVal> &p : data) {
        minY = std::min(minY, p.second);
        maxY = std::max(maxY, p.second);
        double yPava = 0.0;
        e = calcSpline(pavaCoeffs, pavaPoints, p.first, &yPava); ree;
        absRes.push_back(std::abs(p.second - yPava));
    }
    std::vector<double> absResSorted = absRes;
    const std::size_t midIdx = absResSorted.size() / 2;
    std::nth_element(absResSorted.begin(), absResSorted.begin() + static_cast<std::ptrdiff_t>(midIdx), absResSorted.end());
    const double mad = absResSorted[midIdx];
    const double ySpan = std::max(1e-6, maxY - minY);
    const double outlierThresh = std::max(0.02 * ySpan, 4.5 * 1.4826 * mad);

    QVector<QPair<XVal, YVal>> cleanedData;
    cleanedData.reserve(data.size());
    for (int i = 0; i < data.size(); ++i) {
        if (absRes[static_cast<std::size_t>(i)] <= outlierThresh) {
            cleanedData.push_back(data.at(i));
        }
    }
    if (cleanedData.size() < std::max(4, data.size() / 2)) {
        cleanedData = data;
    }

    // Step 3: Fit smooth 2-pass SparseQR Hermite spline on outlier-pruned anchors
    const int qrSegments = std::min(
        m_xSegments,
        static_cast<int>(std::max(1.0, 2.0 * std::sqrt(cleanedData.size() / static_cast<double>(m_minXPredBin))))
    );
    QVector<double> qrCoeffs;
    QVector<double> qrPoints;
    Err qrErr = sparseQrSpline(cleanedData, qrSegments, &qrCoeffs, &qrPoints);
    if (qrErr == eNoError) {
        QVector<double> yDiff;
        yDiff.reserve(cleanedData.size());
        for (const QPair<XVal, YVal> &p : cleanedData) {
            double y = 0.0;
            if (calcSpline(qrCoeffs, qrPoints, p.first, &y) != eNoError) {
                qrErr = eValueError;
                break;
            }
            yDiff.push_back(std::abs(p.second - y));
        }
        if (qrErr == eNoError && !yDiff.isEmpty()) {
            QVector<double> yDiffSorted = yDiff;
            std::sort(yDiffSorted.begin(), yDiffSorted.end());
            const double maxKeep = yDiffSorted[static_cast<int>(0.8 * yDiffSorted.size())];
            QVector<QPair<XVal, YVal>> tempData;
            tempData.reserve(cleanedData.size());
            for (int i = 0; i < cleanedData.size(); ++i) {
                if (yDiff[i] <= maxKeep + std::numeric_limits<double>::min()) {
                    tempData.push_back(cleanedData.at(i));
                }
            }
            if (tempData.size() >= 4) {
                const int qrSegments2 = std::min(
                    m_xSegments,
                    static_cast<int>(std::max(1.0, 2.0 * std::sqrt(tempData.size() / static_cast<double>(m_minXPredBin))))
                );
                QVector<double> qrCoeffs2;
                QVector<double> qrPoints2;
                if (sparseQrSpline(tempData, qrSegments2, &qrCoeffs2, &qrPoints2) == eNoError
                    && isMonotoneSpline(qrCoeffs2, qrPoints2)) {
                    m_coeffs = std::move(qrCoeffs2);
                    m_points = std::move(qrPoints2);
                    ERR_RETURN
                }
            }
        }
        if (qrErr == eNoError && isMonotoneSpline(qrCoeffs, qrPoints)) {
            m_coeffs = std::move(qrCoeffs);
            m_points = std::move(qrPoints);
            ERR_RETURN
        }
    }

    // Step 4: Guaranteed monotone fallback only if SparseQR inverted
    m_coeffs = std::move(pavaCoeffs);
    m_points = std::move(pavaPoints);
    ERR_RETURN
}

Err XYMappermatic::predictY(double x, double *y) const {

    ERR_INIT

    e = ErrorUtils::isNotEmpty(m_coeffs); ree;
    e = calcSpline(m_coeffs, m_points, x, y); ree;

    ERR_RETURN
}

Err XYMappermatic::_splineTestAccess(
        const QVector<QPair<XVal, YVal>> &data,
        int segments,
        QVector<double> *coeffs,
        QVector<double> *points
        ) {

    ERR_INIT
    e = pavaPchipSpline(data, segments, coeffs, points); ree
    ERR_RETURN
}
