#include "PostNeuralNetCompetition.h"

#include "AminoAcids.h"
#include "CandidateScores.h"
#include "FragmentCompetition.h"
#include "ParallelUtils.h"
#include "TargetDecoyCandidatePair.h"

#include <QHash>
#include <QSet>
#include <QtConcurrent/QtConcurrent>

#include <algorithm>
#include <cmath>
#include <vector>

namespace {

bool decoy(const CandidateScores *candidate) {
    return candidate->isDecoy || candidate->targetDecoyCandidatePair->isDecoy();
}

QString precursorKey(const CandidateScores *candidate) {
    const auto origin = candidate->targetDecoyCandidatePair->peptideStringWithMods();
    const QString reported = candidate->isDecoy
        ? AminoAcids::mutatePenultimatePeptideResidues(origin) : origin;
    // Keep origin and reported sequence separate so distinct decoy origins that
    // share a synthetic display sequence remain distinct.
    return (decoy(candidate) ? QStringLiteral("D|") : QStringLiteral("T|"))
        + origin + "|" + reported + "|"
        + QString::number(candidate->targetDecoyCandidatePair->charge());
}

} // namespace

Error::Err PostNeuralNetCompetition::apply(
    int minimumSharedFragments, QVector<CandidateScores*> *candidates, bool retainZeroEvidenceWinner) {
    if (candidates == nullptr) return Error::eValueError;
    if (minimumSharedFragments == 0) return Error::eNoError;
    if (minimumSharedFragments < 2 || minimumSharedFragments > 12) return Error::eValueError;

    QSet<const CandidateScores*> seen;
    seen.reserve(candidates->size());
    for (const CandidateScores *candidate : *candidates) {
        if (candidate == nullptr || candidate->targetDecoyCandidatePair == nullptr
            || seen.contains(candidate)
            || !std::isfinite(candidate->classifierScore)
            || candidate->classifierScore < 0.0) {
            return Error::eValueError;
        }
        seen.insert(candidate);
    }
    if (candidates->isEmpty()) return Error::eNoError;

    // Use the held-out NN score only for equal-evidence physical ties; the
    // competition routine handles its lower-is-better direction directly.
    const auto error = FragmentCompetition::removeCompetingCandidates(
        true,
        candidates,
        minimumSharedFragments,
        FragmentCompetition::TieBreakMetric::ClassifierScore, retainZeroEvidenceWinner);
    if (error != Error::eNoError) return error;

    const int n = candidates->size();
    QVector<QString> keys(n);
    if (n < 4096) {
        for (int index = 0; index < n; ++index) {
            keys[index] = precursorKey(candidates->at(index));
        }
    } else {
        const int chunks = std::min(n, ParallelUtils::globalThreadPoolThreadCount());
        const int chunkSize = (n + chunks - 1) / chunks;
        QVector<QFuture<void>> futures;
        futures.reserve(chunks);
        for (int c = 0; c < chunks; ++c) {
            const int start = c * chunkSize;
            const int end = std::min(n, start + chunkSize);
            if (start >= end) break;
            futures.push_back(QtConcurrent::run([candidates, &keys, start, end]() {
                for (int index = start; index < end; ++index) {
                    keys[index] = precursorKey(candidates->at(index));
                }
            }));
        }
        for (auto &f : futures) {
            f.waitForFinished();
        }
    }

    QHash<QString, CandidateScores*> best;
    best.reserve(n);
    for (int index = 0; index < n; ++index) {
        CandidateScores *candidate = candidates->at(index);
        const QString &key = keys.at(index);
        CandidateScores *previous = best.value(key, nullptr);
        bool take = (previous == nullptr);
        if (!take) {
            if (candidate->targetKey != previous->targetKey
                && candidate->classifierScore <= 0.01
                && previous->classifierScore <= 0.01
                && candidate->featuresArray.size() > TargetWindowLocation
                && previous->featuresArray.size() > TargetWindowLocation) {
                const float cd = std::abs(candidate->featuresArray.at(TargetWindowLocation));
                const float pd = std::abs(previous->featuresArray.at(TargetWindowLocation));
                take = (std::abs(cd - pd) > 1e-3f)
                    ? (cd < pd)
                    : (candidate->classifierScore < previous->classifierScore);
            } else {
                take = (candidate->classifierScore < previous->classifierScore);
            }
        }
        if (take) {
            best.insert(key, candidate);
        }
    }

    QVector<CandidateScores*> retained;
    retained.reserve(best.size());
    for (int index = 0; index < candidates->size(); ++index) {
        if (best.value(keys.at(index)) == candidates->at(index)) {
            retained.push_back(candidates->at(index));
        }
    }

    // Exact probability ordering is required after physical competition can
    // remove rows from an approximately sorted NN/LDA sequence.
    std::vector<CandidateScores*> ranked(retained.begin(), retained.end());
    std::stable_sort(ranked.begin(), ranked.end(), [](const auto *left, const auto *right) {
        if (left->classifierScore != right->classifierScore) {
            return left->classifierScore < right->classifierScore;
        }
        return decoy(left) > decoy(right);
    });

    struct Block { std::size_t begin, end; double q; };
    std::vector<Block> blocks;
    int targets = 0;
    int decoys = 0;
    for (std::size_t begin = 0; begin < ranked.size();) {
        std::size_t end = begin;
        while (end < ranked.size()
               && ranked[end]->classifierScore == ranked[begin]->classifierScore) {
            decoy(ranked[end]) ? ++decoys : ++targets;
            ++end;
        }
        blocks.push_back({begin, end,
            std::min(1.0, (decoys + 1.0) / std::max(targets, 1))});
        begin = end;
    }

    double q = 1.0;
    for (auto block = blocks.rbegin(); block != blocks.rend(); ++block) {
        q = std::min(q, block->q);
        for (std::size_t index = block->begin; index < block->end; ++index) {
            CandidateScores *candidate = ranked[index];
            candidate->qValue = q;
        }
    }

    *candidates = QVector<CandidateScores*>(ranked.begin(), ranked.end());
    return Error::eNoError;
}
