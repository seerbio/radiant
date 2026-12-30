#include "FragmentCompetition.h"

#include "CandidateScores.h"
#include "ParallelUtils.h"

#include <QtConcurrent/QtConcurrent>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <unordered_map>
#include <vector>

namespace {

constexpr int ionCount = 12;
constexpr double precursorTolerance = 5.0 * 1.0e-6;
constexpr double fragmentTolerance = 20.0 * 1.0e-6;
constexpr double minimumTraceCosine = 0.5;
constexpr double maximumApexWidthFraction = 0.5;

struct Candidate {
    double priority;
    QString peptide;
    int inputIndex;
    double mass;
    double charge;
    double apex;
    double width;
    bool isDecoy;
    const void *targetDecoyPair = nullptr;
    QString targetKey;
    double targetWindowLocation = 0.0;
    std::array<double, ionCount> searched{};
    std::array<double, ionCount> weighted{};
    std::array<bool, ionCount> supported{};
    int supportedCount = 0;
};

bool isNoPeakPlaceholder(const CandidateScores &scores) {
    if (scores.scanNumber == -1 && scores.integrations.isEmpty() && scores.featuresArray.isEmpty()) {
        return true;
    }
    if (scores.scanNumber != -1 || !scores.integrations.isEmpty()
        || scores.featuresArray.size() != FeaturesSize
        || scores.featuresArray.at(CosineSimSum100) != 0.0f) {
        return false;
    }
    for (int ion = 0; ion < ionCount; ++ion) {
        if (scores.featuresArray.at(MzFoundMean1 + ion) != 0.0f) {
            return false;
        }
    }
    return true;
}

bool fragmentsMatch(double first, double second) {
    return std::abs(first - second) <= fragmentTolerance * std::max(first, second);
}

bool readEvidence(const FragmentCompetition::Evidence &e, int inputIndex, Candidate *candidate) {
    candidate->inputIndex = inputIndex;
    candidate->mass = e.mass;
    candidate->charge = e.charge;
    candidate->apex = e.apex;
    candidate->width = e.width;
    candidate->priority = e.priority;
    candidate->peptide = e.reportedPeptide;
    candidate->isDecoy = e.isDecoy;
    if (!std::isfinite(e.mass) || e.mass <= 0.0
        || !std::isfinite(e.charge) || e.charge <= 0.0
        || e.charge != std::floor(e.charge)
        || !std::isfinite(e.apex)
        || !std::isfinite(e.width) || e.width <= 0.0
        || !std::isfinite(e.priority)) return false;
    candidate->searched = e.searched;
    for (int ion = 0; ion < ionCount; ++ion) {
        candidate->supported[ion] = std::isfinite(e.searched[ion])
            && e.searched[ion] > 0.0
            && std::isfinite(e.intensity[ion]) && e.intensity[ion] > 0.0
            && std::isfinite(e.cosine[ion]) && e.cosine[ion] >= minimumTraceCosine;
        if (candidate->supported[ion]) {
            const double clippedCosine = std::min(e.cosine[ion], 1.0);
            candidate->weighted[ion] = e.intensity[ion] * (clippedCosine * clippedCosine);
        }
    }

    std::array<int, ionCount> ordered;
    std::iota(ordered.begin(), ordered.end(), 0);
    std::stable_sort(ordered.begin(), ordered.end(), [candidate](int left, int right) {
        return candidate->weighted[left] > candidate->weighted[right];
    });
    std::array<int, ionCount> retained{};
    for (int ion : ordered) {
        if (!candidate->supported[ion]) {
            continue;
        }
        bool duplicate = false;
        for (int previous = 0; previous < candidate->supportedCount; ++previous) {
            if (fragmentsMatch(candidate->searched[ion], candidate->searched[retained[previous]])) {
                duplicate = true;
                break;
            }
        }
        if (duplicate) {
            candidate->supported[ion] = false;
            candidate->weighted[ion] = 0.0;
        } else {
            retained[candidate->supportedCount++] = ion;
        }
    }
    return true;
}

bool shareEnoughFragments(
    const Candidate &first, const Candidate &second, int minimumSharedFragments) {
    if (first.supportedCount < minimumSharedFragments
        || second.supportedCount < minimumSharedFragments) {
        return false;
    }
    std::array<bool, ionCount> matchedFirst{};
    std::array<bool, ionCount> matchedSecond{};
    for (int left = 0; left < ionCount; ++left) {
        if (!first.supported[left]) continue;
        for (int right = 0; right < ionCount; ++right) {
            if (second.supported[right]
                && fragmentsMatch(first.searched[left], second.searched[right])) {
                matchedFirst[left] = true;
                matchedSecond[right] = true;
            }
        }
    }
    return std::count(matchedFirst.begin(), matchedFirst.end(), true) >= minimumSharedFragments
        && std::count(matchedSecond.begin(), matchedSecond.end(), true) >= minimumSharedFragments;
}

int findRoot(int index, std::vector<int> *parents) {
    while ((*parents)[index] != index) {
        (*parents)[index] = (*parents)[(*parents)[index]];
        index = (*parents)[index];
    }
    return index;
}

bool winsTie(const Candidate &first, const Candidate &second) {
    if (first.priority != second.priority) {
        return first.priority > second.priority;
    }
    if (first.isDecoy != second.isDecoy) {
        return first.isDecoy;
    }
    const int peptideOrder = QString::compare(first.peptide, second.peptide);
    if (peptideOrder != 0) return peptideOrder < 0;
    if (first.apex != second.apex) return first.apex < second.apex;
    if (first.mass != second.mass) return first.mass < second.mass;
    return first.inputIndex < second.inputIndex;
}

void resolveSingleChargeRange(
    const std::vector<Candidate> &observed,
    const std::vector<int> &bucketIndices,
    const std::vector<int> &ordered,
    int rangeStart,
    int rangeEnd,
    int minimumSharedFragments,
    std::vector<uint8_t> *retained) {
    auto &keep = *retained;
    const int count = rangeEnd - rangeStart;
    if (count < 2) return;
    struct PairWindowKey {
        const void *pair;
        bool isDecoy;
        bool operator==(const PairWindowKey &other) const {
            return pair == other.pair && isDecoy == other.isDecoy;
        }
    };
    struct PairWindowKeyHash {
        std::size_t operator()(const PairWindowKey &k) const {
            return std::hash<const void *>{}(k.pair) ^ (k.isDecoy ? 0x9e3779b9u : 0u);
        }
    };

    std::vector<int> parents(static_cast<std::size_t>(count));
    std::iota(parents.begin(), parents.end(), 0);
    std::vector<std::unordered_map<PairWindowKey, QString, PairWindowKeyHash>> componentWindows(
        static_cast<std::size_t>(count));
    for (int i = 0; i < count; ++i) {
        const Candidate &cand = observed[bucketIndices[static_cast<std::size_t>(ordered[static_cast<std::size_t>(rangeStart + i)])]];
        if (cand.targetDecoyPair != nullptr) {
            componentWindows[static_cast<std::size_t>(i)].emplace(
                PairWindowKey{cand.targetDecoyPair, cand.isDecoy},
                cand.targetKey);
        }
    }

    const auto isSamePairCrossWindow = [](const Candidate &a, const Candidate &b) {
        return a.targetDecoyPair != nullptr
            && a.targetDecoyPair == b.targetDecoyPair
            && a.isDecoy == b.isDecoy
            && a.targetKey != b.targetKey;
    };

    for (int pos = 0; pos < count; ++pos) {
        const int firstLocal = ordered[static_cast<std::size_t>(rangeStart + pos)];
        const Candidate &first = observed[bucketIndices[static_cast<std::size_t>(firstLocal)]];
        const double maximumMass = first.mass / (1.0 - precursorTolerance);
        for (int next = pos + 1; next < count; ++next) {
            const int secondLocal = ordered[static_cast<std::size_t>(rangeStart + next)];
            const Candidate &second = observed[bucketIndices[static_cast<std::size_t>(secondLocal)]];
            if (second.mass > maximumMass) break;
            if (isSamePairCrossWindow(first, second)) continue;
            if (std::abs(first.apex - second.apex)
                > maximumApexWidthFraction * std::min(first.width, second.width)) continue;
            if (!shareEnoughFragments(first, second, minimumSharedFragments)) continue;
            const int firstRoot = findRoot(pos, &parents);
            const int secondRoot = findRoot(next, &parents);
            if (firstRoot == secondRoot) continue;
            // Prevent transitive self-competition across overlapping windows:
            // track each component's (targetDecoyPair, isDecoy) -> targetKey and
            // reject conflicting merges by scanning only the smaller component map.
            int keepRoot = firstRoot;
            int mergeRoot = secondRoot;
            if (componentWindows[static_cast<std::size_t>(keepRoot)].size()
                < componentWindows[static_cast<std::size_t>(mergeRoot)].size()) {
                std::swap(keepRoot, mergeRoot);
            }
            const auto &larger = componentWindows[static_cast<std::size_t>(keepRoot)];
            const auto &smaller = componentWindows[static_cast<std::size_t>(mergeRoot)];
            bool wouldSelfCompete = false;
            for (const auto &entry : smaller) {
                const auto it = larger.find(entry.first);
                if (it != larger.end() && it->second != entry.second) {
                    wouldSelfCompete = true;
                    break;
                }
            }
            if (wouldSelfCompete) continue;
            parents[static_cast<std::size_t>(mergeRoot)] = keepRoot;
            auto &dst = componentWindows[static_cast<std::size_t>(keepRoot)];
            auto &src = componentWindows[static_cast<std::size_t>(mergeRoot)];
            for (auto &entry : src) {
                dst.emplace(entry.first, std::move(entry.second));
            }
            src.clear();
        }
    }

    std::vector<int> heads(static_cast<std::size_t>(count), -1);
    std::vector<int> nextMember(static_cast<std::size_t>(count), -1);
    std::vector<int> groupSizes(static_cast<std::size_t>(count), 0);
    for (int idx = count - 1; idx >= 0; --idx) {
        const int root = findRoot(idx, &parents);
        nextMember[static_cast<std::size_t>(idx)] = heads[static_cast<std::size_t>(root)];
        heads[static_cast<std::size_t>(root)] = idx;
        ++groupSizes[static_cast<std::size_t>(root)];
    }
    for (int root = 0; root < count; ++root) {
        if (groupSizes[static_cast<std::size_t>(root)] < 2) continue;
        int winner = -1;
        double bestEvidence = 0.0;
        for (int idx = heads[static_cast<std::size_t>(root)]; idx >= 0; idx = nextMember[static_cast<std::size_t>(idx)]) {
            const int origLocal = ordered[static_cast<std::size_t>(rangeStart + idx)];
            const Candidate &candidate = observed[bucketIndices[static_cast<std::size_t>(origLocal)]];
            keep[candidate.inputIndex] = 0;
            double evidence = 0.0;
            for (int ion = 0; ion < ionCount; ++ion) {
                if (!candidate.supported[ion]) continue;
                bool shared = false;
                for (int other = heads[static_cast<std::size_t>(root)]; other >= 0 && !shared; other = nextMember[static_cast<std::size_t>(other)]) {
                    if (other == idx) continue;
                    const int otherOrigLocal = ordered[static_cast<std::size_t>(rangeStart + other)];
                    const Candidate &otherCand = observed[bucketIndices[static_cast<std::size_t>(otherOrigLocal)]];
                    if (candidate.targetDecoyPair != nullptr
                        && candidate.targetDecoyPair == otherCand.targetDecoyPair
                        && candidate.isDecoy == otherCand.isDecoy
                        && candidate.targetKey != otherCand.targetKey) {
                        continue;
                    }
                    for (double mz : otherCand.searched) {
                        if (std::isfinite(mz) && mz > 0.0
                            && fragmentsMatch(candidate.searched[ion], mz)) {
                            shared = true;
                            break;
                        }
                    }
                }
                if (!shared) evidence += candidate.weighted[ion];
            }
            if (winner < 0 || evidence > bestEvidence
                || (evidence == bestEvidence && winsTie(candidate, observed[bucketIndices[static_cast<std::size_t>(ordered[static_cast<std::size_t>(rangeStart + winner)])]]))) {
                winner = idx;
                bestEvidence = evidence;
            }
        }
        if (winner >= 0 && bestEvidence > 0.0) {
            keep[observed[bucketIndices[static_cast<std::size_t>(ordered[static_cast<std::size_t>(rangeStart + winner)])]].inputIndex] = 1;
        }
    }
}

void resolveSingleCharge(
    const std::vector<Candidate> &observed,
    const std::vector<int> &bucketIndices,
    int minimumSharedFragments,
    std::vector<uint8_t> *retained) {
    const int count = static_cast<int>(bucketIndices.size());
    if (count < 2) return;
    std::vector<int> ordered(static_cast<std::size_t>(count));
    std::iota(ordered.begin(), ordered.end(), 0);
    if (count >= 65536) {
        ParallelUtils::parallelSort(ordered.begin(), ordered.end(), [&](int left, int right) {
            const double ml = observed[bucketIndices[static_cast<std::size_t>(left)]].mass;
            const double mr = observed[bucketIndices[static_cast<std::size_t>(right)]].mass;
            return (ml < mr) || (ml == mr && left < right);
        });
    } else {
        std::stable_sort(ordered.begin(), ordered.end(), [&](int left, int right) {
            return observed[bucketIndices[static_cast<std::size_t>(left)]].mass
                 < observed[bucketIndices[static_cast<std::size_t>(right)]].mass;
        });
    }

    if (count < 32768) {
        resolveSingleChargeRange(observed, bucketIndices, ordered, 0, count, minimumSharedFragments, retained);
        return;
    }

    const int maxTasks = qBound(1, ParallelUtils::globalThreadPoolThreadCount(), 32);
    const int targetChunk = std::max(4096, (count + maxTasks - 1) / maxTasks);
    std::vector<std::pair<int, int>> ranges;
    int rStart = 0;
    while (rStart < count) {
        int probe = std::min(count, rStart + targetChunk);
        while (probe < count) {
            const double prevMass = observed[bucketIndices[static_cast<std::size_t>(ordered[static_cast<std::size_t>(probe - 1)])]].mass;
            const double curMass = observed[bucketIndices[static_cast<std::size_t>(ordered[static_cast<std::size_t>(probe)])]].mass;
            if (curMass > prevMass / (1.0 - precursorTolerance)) {
                break;
            }
            ++probe;
        }
        ranges.emplace_back(rStart, probe);
        rStart = probe;
    }

    if (ranges.size() <= 1) {
        resolveSingleChargeRange(observed, bucketIndices, ordered, 0, count, minimumSharedFragments, retained);
        return;
    }

    QVector<QFuture<void>> futs;
    futs.reserve(static_cast<int>(ranges.size()));
    for (const auto &rg : ranges) {
        futs.push_back(QtConcurrent::run([&observed, &bucketIndices, &ordered, rg, minimumSharedFragments, retained]() {
            resolveSingleChargeRange(observed, bucketIndices, ordered, rg.first, rg.second, minimumSharedFragments, retained);
        }));
    }
    for (auto &f : futs) f.waitForFinished();
}

void resolve(
    std::vector<Candidate> &observed, int minimumSharedFragments,
    std::vector<uint8_t> *retained) {
    const int count = static_cast<int>(observed.size());
    if (count < 2) return;

    std::unordered_map<int, std::vector<int>> chargeBuckets;
    for (int idx = 0; idx < count; ++idx) {
        chargeBuckets[static_cast<int>(observed[idx].charge)].push_back(idx);
    }

    const bool hasLargeChargeBucket = std::any_of(
        chargeBuckets.begin(), chargeBuckets.end(), [](const auto &entry) {
            return entry.second.size() >= 32768;
        });
    if (hasLargeChargeBucket || chargeBuckets.size() <= 1 || count < 4096) {
        for (const auto &entry : chargeBuckets) {
            resolveSingleCharge(observed, entry.second, minimumSharedFragments, retained);
        }
        return;
    }

    QVector<QFuture<void>> futures;
    futures.reserve(static_cast<int>(chargeBuckets.size()));
    for (const auto &entry : chargeBuckets) {
        const std::vector<int> *bucketPtr = &entry.second;
        futures.push_back(QtConcurrent::run([&observed, bucketPtr, minimumSharedFragments, retained]() {
            resolveSingleCharge(observed, *bucketPtr, minimumSharedFragments, retained);
        }));
    }
    for (auto &f : futures) {
        f.waitForFinished();
    }
}

bool readCandidate(
    const CandidateScores &scores,
    int inputIndex,
    FragmentCompetition::TieBreakMetric tieBreakMetric,
    Candidate *candidate) {
    if (scores.targetDecoyCandidatePair == nullptr || scores.featuresArray.size() != FeaturesSize
        || scores.integrations.size() < ionCount) return false;
    FragmentCompetition::Evidence e;
    e.mass = scores.featuresArray.at(Mass);
    e.charge = scores.featuresArray.at(Charge);
    e.apex = scores.scanTime;
    e.width = static_cast<double>(scores.scanTimeEnd) - scores.scanTimeStart;
    e.priority = tieBreakMetric == FragmentCompetition::TieBreakMetric::ClassifierScore
        ? -scores.classifierScore : scores.discriminantScore;
    e.isDecoy = scores.isDecoy || scores.targetDecoyCandidatePair->isDecoy();
    const auto origin = scores.targetDecoyCandidatePair->peptideStringWithMods();
    e.reportedPeptide = scores.isDecoy
        ? AminoAcids::mutatePenultimatePeptideResidues(origin) : origin;
    const auto ions = scores.isDecoy
        ? scores.targetDecoyCandidatePair->ms2IonsDecoy()
        : scores.targetDecoyCandidatePair->ms2IonsTarget();
    e.searched.fill(-1.0);
    for (int ion = 0; ion < std::min(ionCount, ions.size()); ++ion) {
        e.searched[ion] = ions.at(ion).mz;
        e.intensity[ion] = scores.integrations.at(ion);
        e.cosine[ion] = scores.featuresArray.at(CosineSimToAnchor1 + ion);
    }
    if (!readEvidence(e, inputIndex, candidate)) return false;
    candidate->targetDecoyPair = scores.targetDecoyCandidatePair;
    candidate->targetKey = scores.targetKey;
    candidate->targetWindowLocation = scores.featuresArray.at(TargetWindowLocation);
    return true;
}

} // namespace

Error::Err FragmentCompetition::retainEvidence(
    const QVector<Evidence> &evidence, int minimumSharedFragments, QVector<int> *retained) {
    if (retained == nullptr || minimumSharedFragments < 2 || minimumSharedFragments > ionCount)
        return Error::eValueError;
    std::vector<Candidate> observed;
    observed.reserve(evidence.size());
    for (int index = 0; index < evidence.size(); ++index) {
        Candidate candidate;
        if (!readEvidence(evidence.at(index), index, &candidate)) return Error::eValueError;
        observed.push_back(std::move(candidate));
    }
    std::vector<uint8_t> keep(evidence.size(), 1);
    resolve(observed, minimumSharedFragments, &keep);
    QVector<int> output;
    output.reserve(evidence.size());
    for (int index = 0; index < evidence.size(); ++index) {
        if (keep[index]) output.push_back(index);
    }
    *retained = std::move(output);
    return Error::eNoError;
}

Error::Err FragmentCompetition::removeCompetingCandidates(
    bool enabled,
    QVector<CandidateScores*> *candidates,
    int minimumSharedFragments,
    TieBreakMetric tieBreakMetric) {
    if (candidates == nullptr) return Error::eValueError;
    if (!enabled || candidates->isEmpty()) return Error::eNoError;
    if (minimumSharedFragments < 2 || minimumSharedFragments > ionCount)
        return Error::eValueError;
    const int n = candidates->size();
    std::vector<Candidate> observed;
    std::vector<uint8_t> keep(n, 1);

    if (n < 4096) {
        observed.reserve(n);
        for (int input = 0; input < n; ++input) {
            const CandidateScores *scores = candidates->at(input);
            if (scores == nullptr) {
                keep[input] = 0;
                continue;
            }
            if (isNoPeakPlaceholder(*scores)) continue;
            Candidate candidate;
            if (!readCandidate(*scores, input, tieBreakMetric, &candidate)) {
                qWarning() << "Invalid candidate for fragment competition at row" << input;
                return Error::eValueError;
            }
            observed.push_back(std::move(candidate));
        }
    } else {
        const int chunks = std::min(n, ParallelUtils::globalThreadPoolThreadCount());
        const int chunkSize = (n + chunks - 1) / chunks;
        struct ChunkOut {
            std::vector<Candidate> items;
            int invalidRow = -1;
        };
        std::vector<ChunkOut> chunkOuts(static_cast<std::size_t>(chunks));
        QVector<QFuture<void>> futures;
        futures.reserve(chunks);
        for (int c = 0; c < chunks; ++c) {
            const int start = c * chunkSize;
            const int end = std::min(n, start + chunkSize);
            if (start >= end) break;
            futures.push_back(QtConcurrent::run([candidates, &keep, &chunkOuts, tieBreakMetric, c, start, end]() {
                ChunkOut &out = chunkOuts[static_cast<std::size_t>(c)];
                out.items.reserve(static_cast<std::size_t>(end - start));
                for (int input = start; input < end; ++input) {
                    const CandidateScores *scores = candidates->at(input);
                    if (scores == nullptr) {
                        keep[input] = 0;
                        continue;
                    }
                    if (isNoPeakPlaceholder(*scores)) continue;
                    Candidate candidate;
                    if (!readCandidate(*scores, input, tieBreakMetric, &candidate)) {
                        out.invalidRow = input;
                        return;
                    }
                    out.items.push_back(std::move(candidate));
                }
            }));
        }
        for (auto &f : futures) {
            f.waitForFinished();
        }
        std::size_t totalObserved = 0;
        for (const ChunkOut &out : chunkOuts) {
            if (out.invalidRow >= 0) {
                qWarning() << "Invalid candidate for fragment competition at row" << out.invalidRow;
                return Error::eValueError;
            }
            totalObserved += out.items.size();
        }
        observed.reserve(totalObserved);
        for (ChunkOut &out : chunkOuts) {
            for (Candidate &cand : out.items) {
                observed.push_back(std::move(cand));
            }
        }
    }

    resolve(observed, minimumSharedFragments, &keep);
    QVector<CandidateScores*> retained;
    retained.reserve(n);
    for (int index = 0; index < n; ++index) {
        if (keep[index]) retained.push_back(candidates->at(index));
    }
    *candidates = std::move(retained);
    return Error::eNoError;
}
