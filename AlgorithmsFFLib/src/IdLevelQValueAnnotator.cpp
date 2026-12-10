#include "IdLevelQValueAnnotator.h"

#include "CandidateScores.h"
#include "ErrorUtils.h"
#include "MathUtils.h"
#include "ParallelUtils.h"
#include "TargetDecoyCandidatePair.h"

#include <QtConcurrent/QtConcurrent>
#include <algorithm>
#include <cmath>
#include <vector>

namespace {

    enum class IdLevel {
        Precursor,
        Peptide,
        Protein
    };

    bool isDecoy(const CandidateScores *candidateScores) {
        return candidateScores->isDecoy || candidateScores->targetDecoyCandidatePair->isDecoy();
    }

    double scoreForFdr(const CandidateScores *candidateScores, const bool useClassifierScore) {
        if (useClassifierScore && candidateScores->classifierScore > 0.0) {
            return 1.0 / candidateScores->classifierScore;
        }
        return candidateScores->discriminantScore;
    }

    QString cleanedProteinGroup(const QString &proteinGroup) {
        QString key = proteinGroup.trimmed();
        key.replace(",", " ");
        return key;
    }

    QString keyForLevel(const CandidateScores *candidateScores, const IdLevel idLevel) {
        const QString peptide = candidateScores->targetDecoyCandidatePair->peptideStringWithMods();
        switch (idLevel) {
            case IdLevel::Precursor:
                return peptide + "|" + QString::number(candidateScores->targetDecoyCandidatePair->charge());
            case IdLevel::Peptide:
                return peptide;
            case IdLevel::Protein:
                return cleanedProteinGroup(candidateScores->proteinGroup);
        }
        return {};
    }

    void resetLevelFields(QVector<CandidateScores*> *candidateScores) {
        for (CandidateScores *candidateScore : *candidateScores) {
            candidateScore->precursorQValue = 1.0;
            candidateScore->peptideQValue = 1.0;
            candidateScore->proteinQValue = 1.0;
            candidateScore->isBestPrecursorCandidate = 0;
            candidateScore->isBestPeptideCandidate = 0;
            candidateScore->isBestProteinCandidate = 0;
        }
    }

    void setQValue(CandidateScores *candidateScores, const IdLevel idLevel, const double qValue) {
        switch (idLevel) {
            case IdLevel::Precursor:
                candidateScores->precursorQValue = qValue;
                break;
            case IdLevel::Peptide:
                candidateScores->peptideQValue = qValue;
                break;
            case IdLevel::Protein:
                candidateScores->proteinQValue = qValue;
                break;
        }
    }

    void setBestFlag(CandidateScores *candidateScores, const IdLevel idLevel) {
        switch (idLevel) {
            case IdLevel::Precursor:
                candidateScores->isBestPrecursorCandidate = 1;
                break;
            case IdLevel::Peptide:
                candidateScores->isBestPeptideCandidate = 1;
                break;
            case IdLevel::Protein:
                candidateScores->isBestProteinCandidate = 1;
                break;
        }
    }

    Err annotateLevel(
        const IdLevel idLevel,
        QVector<CandidateScores*> *candidateScores,
        const bool useClassifierScore
        ) {
        ERR_INIT

        const int n = candidateScores->size();
        QVector<QString> keys(n);
        if (n < 4096) {
            for (int i = 0; i < n; ++i) {
                keys[i] = keyForLevel(candidateScores->at(i), idLevel);
            }
        } else {
            const int chunks = qBound(1, ParallelUtils::globalThreadPoolThreadCount(), n);
            const int chunkSize = (n + chunks - 1) / chunks;
            QVector<QFuture<void>> futs;
            futs.reserve(chunks);
            for (int c = 0; c < chunks; ++c) {
                const int start = c * chunkSize;
                const int end = std::min(n, start + chunkSize);
                if (start >= end) break;
                futs.push_back(QtConcurrent::run([candidateScores, &keys, idLevel, start, end]() {
                    for (int i = start; i < end; ++i) {
                        keys[i] = keyForLevel(candidateScores->at(i), idLevel);
                    }
                }));
            }
            for (auto &f : futs) f.waitForFinished();
        }

        struct BestEntry {
            CandidateScores *bestCandidate = nullptr;
            double bestScore = 0.0;
            double qValue = 1.0;
        };

        QHash<QString, BestEntry> targetMap;
        QHash<QString, BestEntry> decoyMap;
        targetMap.reserve(n);
        decoyMap.reserve(n / 2 + 1);

        for (int i = 0; i < n; ++i) {
            const QString &key = keys.at(i);
            if (key.isEmpty()) {
                continue;
            }
            CandidateScores *candidateScore = candidateScores->at(i);
            const bool decoy = isDecoy(candidateScore);
            const double score = scoreForFdr(candidateScore, useClassifierScore);
            QHash<QString, BestEntry> &m = decoy ? decoyMap : targetMap;
            auto it = m.find(key);
            if (it == m.end()) {
                m.insert(key, BestEntry{candidateScore, score, 1.0});
            } else if (score > it->bestScore) {
                it->bestCandidate = candidateScore;
                it->bestScore = score;
            }
        }

        for (auto it = targetMap.constBegin(); it != targetMap.constEnd(); ++it) {
            setBestFlag(it.value().bestCandidate, idLevel);
        }
        for (auto it = decoyMap.constBegin(); it != decoyMap.constEnd(); ++it) {
            setBestFlag(it.value().bestCandidate, idLevel);
        }

        if (targetMap.isEmpty() || decoyMap.isEmpty()) {
            ERR_RETURN
        }

        const int nTargets = targetMap.size();
        const int nDecoys = decoyMap.size();
        std::vector<BestEntry*> targetEntries;
        targetEntries.reserve(static_cast<size_t>(nTargets));
        std::vector<double> targetScores;
        targetScores.reserve(static_cast<size_t>(nTargets));
        for (auto it = targetMap.begin(); it != targetMap.end(); ++it) {
            targetEntries.push_back(&it.value());
            targetScores.push_back(it.value().bestScore);
        }

        std::vector<double> decoyScores;
        decoyScores.reserve(static_cast<size_t>(nDecoys));
        for (auto it = decoyMap.constBegin(); it != decoyMap.constEnd(); ++it) {
            decoyScores.push_back(it.value().bestScore);
        }

        ParallelUtils::parallelSort(targetScores.begin(), targetScores.end(), std::less<double>());
        ParallelUtils::parallelSort(decoyScores.begin(), decoyScores.end(), std::less<double>());

        const double decoyMin = decoyScores.front();
        if (nTargets < 4096) {
            for (int i = 0; i < nTargets; ++i) {
                double score = targetEntries[static_cast<size_t>(i)]->bestScore;
                auto decoyIndexLowest = std::lower_bound(decoyScores.begin(), decoyScores.end(), score);
                if (decoyIndexLowest > decoyScores.begin()) {
                    if (*(decoyIndexLowest - 1) > decoyMin) {
                        score = *(--decoyIndexLowest);
                    }
                }
                auto targetIndexLowest = std::lower_bound(targetScores.begin(), targetScores.end(), score);
                const long targetCount = std::distance(targetIndexLowest, targetScores.end());
                const long decoyCount = std::distance(decoyIndexLowest, decoyScores.end());
                targetEntries[static_cast<size_t>(i)]->qValue = std::min(
                    1.0,
                    static_cast<double>(std::max(0L, decoyCount)) / static_cast<double>(std::max(1L, targetCount)));
            }
        } else {
            const int chunks = qBound(1, ParallelUtils::globalThreadPoolThreadCount(), nTargets);
            const int chunkSize = (nTargets + chunks - 1) / chunks;
            QVector<QFuture<void>> futs;
            futs.reserve(chunks);
            for (int c = 0; c < chunks; ++c) {
                const int start = c * chunkSize;
                const int end = std::min(nTargets, start + chunkSize);
                if (start >= end) break;
                futs.push_back(QtConcurrent::run([&targetEntries, &targetScores, &decoyScores, decoyMin, start, end]() {
                    for (int i = start; i < end; ++i) {
                        double score = targetEntries[static_cast<size_t>(i)]->bestScore;
                        auto decoyIndexLowest = std::lower_bound(decoyScores.begin(), decoyScores.end(), score);
                        if (decoyIndexLowest > decoyScores.begin()) {
                            if (*(decoyIndexLowest - 1) > decoyMin) {
                                score = *(--decoyIndexLowest);
                            }
                        }
                        auto targetIndexLowest = std::lower_bound(targetScores.begin(), targetScores.end(), score);
                        const long targetCount = std::distance(targetIndexLowest, targetScores.end());
                        const long decoyCount = std::distance(decoyIndexLowest, decoyScores.end());
                        targetEntries[static_cast<size_t>(i)]->qValue = std::min(
                            1.0,
                            static_cast<double>(std::max(0L, decoyCount)) / static_cast<double>(std::max(1L, targetCount)));
                    }
                }));
            }
            for (auto &f : futs) f.waitForFinished();
        }

        for (int i = 0; i < n; ++i) {
            CandidateScores *candidateScore = candidateScores->at(i);
            if (isDecoy(candidateScore)) {
                continue;
            }
            const QString &key = keys.at(i);
            if (key.isEmpty()) {
                continue;
            }
            auto it = targetMap.constFind(key);
            if (it != targetMap.constEnd()) {
                setQValue(candidateScore, idLevel, it.value().qValue);
            }
        }

        ERR_RETURN
    }

    QString localRtStratum(const CandidateScores *candidateScores, const double localRtBinSeconds) {
        if (localRtBinSeconds <= 0.0 || candidateScores == nullptr || candidateScores->scanTime < 0.0) {
            return QStringLiteral("global");
        }

        return QString::number(static_cast<int>(std::floor(candidateScores->scanTime / localRtBinSeconds)));
    }

    Err annotateLevelLocalRt(
        const IdLevel idLevel,
        QVector<CandidateScores*> *candidateScores,
        const bool useClassifierScore,
        const double localRtBinSeconds
        ) {

        ERR_INIT

        if (localRtBinSeconds <= 0.0) {
            e = annotateLevel(idLevel, candidateScores, useClassifierScore); ree;
            ERR_RETURN
        }

        QHash<QString, QVector<CandidateScores*>> stratumVsCandidates;
        for (CandidateScores *candidateScore : *candidateScores) {
            stratumVsCandidates[localRtStratum(candidateScore, localRtBinSeconds)].push_back(candidateScore);
        }

        for (auto it = stratumVsCandidates.begin(); it != stratumVsCandidates.end(); ++it) {
            QVector<CandidateScores*> stratumCandidates = it.value();
            e = annotateLevel(idLevel, &stratumCandidates, useClassifierScore); ree;
        }

        ERR_RETURN
    }

} // namespace

Err IdLevelQValueAnnotator::annotate(
    QVector<CandidateScores*> *candidateScores,
    const bool useClassifierScore,
    const double localRtBinSeconds
    ) {
    ERR_INIT

    e = ErrorUtils::isFalse(candidateScores->isEmpty()); ree;

    resetLevelFields(candidateScores);

    if (candidateScores->size() < 4096) {
        e = annotateLevelLocalRt(IdLevel::Precursor, candidateScores, useClassifierScore, localRtBinSeconds); ree;
        e = annotateLevelLocalRt(IdLevel::Peptide, candidateScores, useClassifierScore, localRtBinSeconds); ree;
        e = annotateLevelLocalRt(IdLevel::Protein, candidateScores, useClassifierScore, localRtBinSeconds); ree;
    } else {
        // Precursor, Peptide, and Protein write to completely disjoint fields on CandidateScores.
        auto fPrec = QtConcurrent::run([candidateScores, useClassifierScore, localRtBinSeconds]() {
            return annotateLevelLocalRt(IdLevel::Precursor, candidateScores, useClassifierScore, localRtBinSeconds);
        });
        auto fPep = QtConcurrent::run([candidateScores, useClassifierScore, localRtBinSeconds]() {
            return annotateLevelLocalRt(IdLevel::Peptide, candidateScores, useClassifierScore, localRtBinSeconds);
        });
        auto fProt = QtConcurrent::run([candidateScores, useClassifierScore, localRtBinSeconds]() {
            return annotateLevelLocalRt(IdLevel::Protein, candidateScores, useClassifierScore, localRtBinSeconds);
        });
        const Err e1 = fPrec.result();
        const Err e2 = fPep.result();
        const Err e3 = fProt.result();
        if (e1 != eNoError) { e = e1; ree; }
        if (e2 != eNoError) { e = e2; ree; }
        if (e3 != eNoError) { e = e3; ree; }
    }

    ERR_RETURN
}
