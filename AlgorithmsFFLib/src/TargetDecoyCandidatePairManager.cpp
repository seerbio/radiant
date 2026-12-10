//
// Created by anichols on 10/17/23.
//

#include "TargetDecoyCandidatePairManager.h"

#include "AminoAcids.h"
#include "BiophysicalCalcs.h"
#include "FragLibReader.h"
#include "MolecularFormula.h"
#include "Molecule.h"
#include "ParallelUtils.h"

#include <QElapsedTimer>
#include <QtConcurrent/QtConcurrent>


Err TargetDecoyCandidatePairManager::init(
        const PythiaParameters &pythiaParameters,
        QList<FragLibReaderRow> *fragLibReaderRows
        ) {

    ERR_INIT

    e = ErrorUtils::isTrue(pythiaParameters.isValid()); ree;
    e = ErrorUtils::isFalse(fragLibReaderRows->isEmpty()); ree;

    m_pythiaParameters = pythiaParameters;

    e = buildTargetDecoyCandidatePairs(fragLibReaderRows); ree;

    ERR_RETURN
}

namespace {

    uint64_t hashPeptideUtf16(const QString &s) {
        uint64_t h = 14695981039346656037ULL;
        const ushort *u = reinterpret_cast<const ushort *>(s.unicode());
        const int n = s.size();
        for (int i = 0; i < n; ++i) {
            h ^= static_cast<uint64_t>(u[i]);
            h *= 1099511628211ULL;
        }
        return h;
    }

    void tryPackFragLibReaderRow(FragLibReaderRow *flrr) {
        const int rawCount = flrr->mzVals.size();
        if (flrr->intensityVals.size() != rawCount) {
            return;
        }
        const QChar sepChar = S_GLOBAL_SETTINGS.SEPARATOR;
        const QChar *u = flrr->ionLabels.unicode();
        const int labelLen = flrr->ionLabels.size();

        QVector<PackedFragIon> parsed;
        parsed.reserve(rawCount);

        int pos = 0;
        int ionIdxInRow = 0;
        while (pos < labelLen) {
            while (pos < labelLen && u[pos] == sepChar) {
                ++pos;
            }
            if (pos >= labelLen) {
                break;
            }
            int tokEnd = pos;
            while (tokEnd < labelLen && u[tokEnd] != sepChar) {
                ++tokEnd;
            }
            if (ionIdxInRow >= rawCount) {
                return;
            }

            const int tokLen = tokEnd - pos;
            if (tokLen < 2) {
                return;
            }
            const ushort c0 = u[pos].unicode();
            if (c0 != 'b' && c0 != 'y' && c0 != 'a') {
                return;
            }
            int k = pos + 1;
            int idxVal = 0;
            while (k < tokEnd) {
                const ushort d = u[k].unicode();
                if (d < '0' || d > '9') {
                    break;
                }
                idxVal = idxVal * 10 + static_cast<int>(d - '0');
                ++k;
            }
            if (k == pos + 1 || idxVal < 1 || idxVal > 128) {
                return;
            }
            uint8_t chgCode = 0;
            if (k != tokEnd) {
                if (k + 2 != tokEnd || u[k].unicode() != '^') {
                    return;
                }
                const ushort z = u[k + 1].unicode();
                if (z < '1' || z > '4') {
                    return;
                }
                chgCode = static_cast<uint8_t>(z - '0');
            }

            const float mz = flrr->mzVals.at(ionIdxInRow);
            if (200.0f <= mz && mz <= 1500.0f) {
                PackedFragIon p;
                p.mz = mz;
                p.intensity = flrr->intensityVals.at(ionIdxInRow);
                p.ionIndex = static_cast<int16_t>(idxVal);
                p.labelCharge = chgCode;
                p.series = static_cast<char>(c0);
                parsed.push_back(p);
            }
            ++ionIdxInRow;
            pos = tokEnd + 1;
        }

        if (ionIdxInRow != rawCount) {
            return;
        }

        std::sort(parsed.rbegin(), parsed.rend(), [](const PackedFragIon &l, const PackedFragIon &r) {
            return l.intensity < r.intensity;
        });
        parsed.squeeze();

        flrr->totalRawFragmentCount = rawCount;
        flrr->packedIons = std::move(parsed);
        QVector<float>().swap(flrr->mzVals);
        QVector<float>().swap(flrr->intensityVals);
        QString().swap(flrr->ionLabels);
    }

    float calculateDecoyMassDelta(const PeptideStringWithMods &peptideStringWithMods) {

        static const QMap<QChar, double> diannMutateAminoAcidToMass = AminoAcids::diannMutateAminoAcidToMass();

        const PeptideString &peptideString = peptideStringWithMods.removeUniModChars();

        const int firstIndexToMutate = 1;
        const int secondIndexToMutate = peptideString.size() - 2;

        const double nTermDeltaMass = diannMutateAminoAcidToMass.value(peptideString.at(firstIndexToMutate));
        const double cTermDeltaMass = diannMutateAminoAcidToMass.value(peptideString.at(secondIndexToMutate));

        return nTermDeltaMass + cTermDeltaMass;
    }

    QPair<Err, TargetDecoyCandidatePair> targetDecoyCandidatePairsLoadLogic(
            const FragLibReaderRow &flrr,
            const PythiaParameters &pythiaParameters
            ) {

        ERR_INIT

        PeptideStringWithMods peptideStringWithMods;
        int charge;
        e = TargetDecoyCandidatePairManager::peptideStringWithModsFromPeptideSequenceChargeKey(
                flrr.peptideSequenceChargeKey,
                &peptideStringWithMods,
                &charge
        ); rree;

        const int peptideLength = peptideStringWithMods.sizeNoMods();
        if (peptideLength < pythiaParameters.peptideLengthMin
            || peptideLength > pythiaParameters.peptideLengthMax
            || charge < pythiaParameters.chargeStateMin
            || charge > pythiaParameters.chargeStateMax
            // || flrr.isDecoy == 1
            ) {
            return {e, {}};
        }

        TargetDecoyCandidatePair targetDecoyCandidatePair(
                peptideStringWithMods,
                calculateDecoyMassDelta(peptideStringWithMods)
                );
        targetDecoyCandidatePair.setDecoyFragmentShiftMode(
                pythiaParameters.useAlternativeDecoys
                    ? DecoyFragmentShiftMode::ShiftTerminalByPenultimate
                    : DecoyFragmentShiftMode::ShiftPenultimate
                );

        return {e, targetDecoyCandidatePair};
    }

    void filterNullSequences(QVector<TargetDecoyCandidatePair> *targetDecoyCandidatePairs) {
        const auto terminatorLogic = [](const TargetDecoyCandidatePair &tdcp){return tdcp.peptideStringWithMods().isEmpty();};
        const auto terminator = std::remove_if(targetDecoyCandidatePairs->begin(), targetDecoyCandidatePairs->end(), terminatorLogic);
        targetDecoyCandidatePairs->erase(terminator, targetDecoyCandidatePairs->end());
    }

    void filterLeucineIsoleucineIsomers(
        QVector<TargetDecoyCandidatePair> *targetDecoyCandidatePairs,
        QVector<QString> *survivingNoChargeILOut
        ) {

        const int n = targetDecoyCandidatePairs->size();
        if (n <= 0) {
            survivingNoChargeILOut->clear();
            return;
        }

        QVector<QString> noChargeIL(n);
        std::vector<uint64_t> keyHashes(static_cast<size_t>(n));
        const int chunks = std::min(n, ParallelUtils::globalThreadPoolThreadCount());
        const int chunkSize = (n + chunks - 1) / chunks;
        QVector<QFuture<void>> futures;
        futures.reserve(chunks);
        for (int c = 0; c < chunks; ++c) {
            const int start = c * chunkSize;
            const int end = std::min(n, start + chunkSize);
            if (start >= end) {
                break;
            }
            futures.push_back(QtConcurrent::run([targetDecoyCandidatePairs, &noChargeIL, &keyHashes, start, end]() {
                for (int i = start; i < end; ++i) {
                    const TargetDecoyCandidatePair &tdcp = targetDecoyCandidatePairs->at(i);
                    QString seqIL = tdcp.peptideStringWithMods();
                    seqIL.replace(QLatin1Char('I'), QLatin1Char('L'));
                    uint64_t h = hashPeptideUtf16(seqIL);
                    h ^= static_cast<uint64_t>(static_cast<uint32_t>(tdcp.charge())) + 0x9e3779b97f4a7c15ULL;
                    h *= 1099511628211ULL;
                    keyHashes[static_cast<size_t>(i)] = h;
                    noChargeIL[i] = std::move(seqIL);
                }
            }));
        }
        for (auto &f : futures) {
            f.waitForFinished();
        }

        size_t tableCap = 16;
        while (tableCap < static_cast<size_t>(n) * 2) {
            tableCap <<= 1;
        }
        const size_t mask = tableCap - 1;
        struct DedupSlot {
            uint64_t hash = 0;
            int idx = -1;
        };
        std::vector<DedupSlot> table(tableCap);

        int writeIdx = 0;
        for (int i = 0; i < n; ++i) {
            const uint64_t h = keyHashes[static_cast<size_t>(i)];
            const QString &seqIL = noChargeIL.at(i);
            const int chg = targetDecoyCandidatePairs->at(i).charge();

            size_t slot = static_cast<size_t>(h) & mask;
            bool dup = false;
            while (table[slot].idx >= 0) {
                if (table[slot].hash == h) {
                    const int prev = table[slot].idx;
                    if (targetDecoyCandidatePairs->at(prev).charge() == chg
                        && noChargeIL.at(prev) == seqIL) {
                        dup = true;
                        break;
                    }
                }
                slot = (slot + 1) & mask;
            }
            if (dup) {
                continue;
            }

            if (writeIdx != i) {
                (*targetDecoyCandidatePairs)[writeIdx] = std::move((*targetDecoyCandidatePairs)[i]);
                noChargeIL[writeIdx] = std::move(noChargeIL[i]);
            }
            table[slot] = DedupSlot{h, writeIdx};
            ++writeIdx;
        }
        targetDecoyCandidatePairs->resize(writeIdx);
        noChargeIL.resize(writeIdx);
        *survivingNoChargeILOut = std::move(noChargeIL);
    }

}//namespace
Err TargetDecoyCandidatePairManager::buildTargetDecoyCandidatePairs(
        QList<FragLibReaderRow> *fragLibReaderRows
        ) {

    ERR_INIT

    e = ErrorUtils::isFalse(fragLibReaderRows->isEmpty()); ree;
    e = ErrorUtils::isTrue(m_pythiaParameters.isValid()); ree;

    QElapsedTimer et;
    et.start();

    const int nRows = fragLibReaderRows->size();
    m_targetDecoyCandidatePairs.clear();

    constexpr int parallelFragLibLoadMinRows = 20000;
    if (nRows >= parallelFragLibLoadMinRows) {
        m_targetDecoyCandidatePairs.resize(nRows);
        const int numChunks = qBound(1, ParallelUtils::globalThreadPoolThreadCount(), nRows);
        const int chunkSize = (nRows + numChunks - 1) / numChunks;
        std::vector<Err> chunkErrs(static_cast<size_t>(numChunks), eNoError);
        std::atomic<int> valueErrCount{0};

        QVector<QFuture<void>> futs;
        futs.reserve(numChunks);
        for (int c = 0; c < numChunks; ++c) {
            const int start = c * chunkSize;
            const int end = std::min(nRows, start + chunkSize);
            if (start >= end) {
                break;
            }
            futs.push_back(QtConcurrent::run([&, c, start, end]() {
                for (int i = start; i < end; ++i) {
                    FragLibReaderRow &flrr = (*fragLibReaderRows)[i];
                    auto res = targetDecoyCandidatePairsLoadLogic(flrr, m_pythiaParameters);
                    if (res.first == eValueError) {
                        valueErrCount.fetch_add(1, std::memory_order_relaxed);
                        continue;
                    }
                    if (res.first != eNoError) {
                        chunkErrs[static_cast<size_t>(c)] = res.first;
                        return;
                    }
                    res.second.setFragLibReaderRowPntr(&flrr);
                    QString().swap(flrr.peptideSequenceChargeKey);
                    if (!res.second.peptideStringWithMods().isEmpty()) {
                        tryPackFragLibReaderRow(&flrr);
                    } else {
                        QVector<float>().swap(flrr.mzVals);
                        QVector<float>().swap(flrr.intensityVals);
                        QString().swap(flrr.ionLabels);
                        QString().swap(flrr.proteinGroups);
                    }
                    m_targetDecoyCandidatePairs[i] = std::move(res.second);
                }
            }));
        }
        for (auto &f : futs) {
            f.waitForFinished();
        }
        for (int c = 0; c < numChunks; ++c) {
            e = chunkErrs[static_cast<size_t>(c)]; ree;
        }
        if (valueErrCount.load() > 0) {
            rrr(eValueError);
        }
    }
    else {
        m_targetDecoyCandidatePairs.reserve(nRows);
        for (int i = 0; i < nRows; ++i) {
            FragLibReaderRow &flrr = (*fragLibReaderRows)[i];
            QPair<Err, TargetDecoyCandidatePair> result = targetDecoyCandidatePairsLoadLogic(
                flrr,
                m_pythiaParameters
                );

            if (result.first == eValueError) {
                continue;
            }

            e = result.first; ree;
            m_targetDecoyCandidatePairs.push_back(std::move(result.second));
        }
        e = ErrorUtils::isEqual(fragLibReaderRows->size(), m_targetDecoyCandidatePairs.size()); ree;
        for (int i = 0; i < m_targetDecoyCandidatePairs.size(); i++) {
            FragLibReaderRow &flrr = (*fragLibReaderRows)[i];
            m_targetDecoyCandidatePairs[i].setFragLibReaderRowPntr(&flrr);
            QString().swap(flrr.peptideSequenceChargeKey);
            if (!m_targetDecoyCandidatePairs[i].peptideStringWithMods().isEmpty()) {
                tryPackFragLibReaderRow(&flrr);
            }
        }
    }

    filterNullSequences(&m_targetDecoyCandidatePairs);
    QVector<QString> survivingNoChargeIL;
    filterLeucineIsoleucineIsomers(&m_targetDecoyCandidatePairs, &survivingNoChargeIL);

    // Build flat open-addressed 64-bit hash table over surviving I->L target sequences
    {
        QElapsedTimer etDecoy;
        etDecoy.start();
        const int nSurv = m_targetDecoyCandidatePairs.size();
        if (nSurv > 0) {
            std::vector<uint64_t> survHashes(static_cast<size_t>(nSurv));
            const int chunks = std::min(nSurv, ParallelUtils::globalThreadPoolThreadCount());
            const int chunkSize = (nSurv + chunks - 1) / chunks;
            QVector<QFuture<void>> futs;
            futs.reserve(chunks);
            for (int c = 0; c < chunks; ++c) {
                const int start = c * chunkSize;
                const int end = std::min(nSurv, start + chunkSize);
                if (start >= end) break;
                futs.push_back(QtConcurrent::run([&survivingNoChargeIL, &survHashes, start, end]() {
                    for (int i = start; i < end; ++i) {
                        survHashes[static_cast<size_t>(i)] = hashPeptideUtf16(survivingNoChargeIL.at(i));
                    }
                }));
            }
            for (auto &f : futs) f.waitForFinished();

            size_t cap = 16;
            while (cap < static_cast<size_t>(nSurv) * 2) {
                cap <<= 1;
            }
            const size_t mask = cap - 1;
            struct SeqSlot {
                uint64_t hash = 0;
                int idx = -1;
            };
            std::vector<SeqSlot> seqTable(cap);
            for (int i = 0; i < nSurv; ++i) {
                const uint64_t h = survHashes[static_cast<size_t>(i)];
                const QString &s = survivingNoChargeIL.at(i);
                size_t slot = static_cast<size_t>(h) & mask;
                bool exists = false;
                while (seqTable[slot].idx >= 0) {
                    if (seqTable[slot].hash == h && survivingNoChargeIL.at(seqTable[slot].idx) == s) {
                        exists = true;
                        break;
                    }
                    slot = (slot + 1) & mask;
                }
                if (!exists) {
                    seqTable[slot] = SeqSlot{h, i};
                }
            }
            std::vector<uint64_t>().swap(survHashes);

            std::atomic<int> modifiedTotal{0};
            QVector<QFuture<void>> mangleFuts;
            mangleFuts.reserve(chunks);
            for (int c = 0; c < chunks; ++c) {
                const int start = c * chunkSize;
                const int end = std::min(nSurv, start + chunkSize);
                if (start >= end) break;
                mangleFuts.push_back(QtConcurrent::run([this, &seqTable, &survivingNoChargeIL, mask, &modifiedTotal, start, end]() {
                    int modLocal = 0;
                    for (int i = start; i < end; ++i) {
                        TargetDecoyCandidatePair &tdcp = m_targetDecoyCandidatePairs[i];
                        PeptideString mut = AminoAcids::mutatePenultimatePeptideResidues(tdcp.peptideStringWithMods());
                        mut.replace(QLatin1Char('I'), QLatin1Char('L'));
                        const uint64_t h = hashPeptideUtf16(mut);
                        size_t slot = static_cast<size_t>(h) & mask;
                        while (seqTable[slot].idx >= 0) {
                            if (seqTable[slot].hash == h && survivingNoChargeIL.at(seqTable[slot].idx) == mut) {
                                tdcp.decoySharesSequenceWithOtherTarget(true);
                                ++modLocal;
                                break;
                            }
                            slot = (slot + 1) & mask;
                        }
                    }
                    modifiedTotal.fetch_add(modLocal, std::memory_order_relaxed);
                }));
            }
            for (auto &f : mangleFuts) f.waitForFinished();

            qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed()) << modifiedTotal.load()
                     << "Sequences were found to have decoys that were also targets and were modified!!!!"
                     << etDecoy.elapsed() << "mSec";
        }
    }

    qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed()) << m_targetDecoyCandidatePairs.size() << "Candidates loaded in" << et.elapsed() << "mSec";

    ERR_RETURN
}

namespace {

    int mangleLogic(
        const QHash<PeptideString, bool> &peptideStringIsoleucineReplaceVsIsAlsoDecoy,
        const QVector<TargetDecoyCandidatePair*> &targetDecoyCandidatePairsPntrs
        ) {

        int modified = 0;
        for (TargetDecoyCandidatePair *tdcp : targetDecoyCandidatePairsPntrs) {

            const PeptideString peptideStringWithModsMutated
                = AminoAcids::mutatePenultimatePeptideResidues(tdcp->peptideStringWithMods()).replace('I', 'L');

            if (peptideStringIsoleucineReplaceVsIsAlsoDecoy.contains(peptideStringWithModsMutated)) {
                tdcp->decoySharesSequenceWithOtherTarget(true);
                modified++;
            }
        }

        return modified;
    }

}
Err TargetDecoyCandidatePairManager::filterDecoySequencesThatAreAlsoTargetSequences() {

    ERR_INIT
    e = ErrorUtils::isNotEmpty(m_targetDecoyCandidatePairs); ree;

    QElapsedTimer et;
    et.start();

    QHash<PeptideString, bool> peptideStringIsoleucineReplaceVsIsAlsoDecoy;
    peptideStringIsoleucineReplaceVsIsAlsoDecoy.reserve(m_targetDecoyCandidatePairs.size());
    for (TargetDecoyCandidatePair &tdcp : m_targetDecoyCandidatePairs) {
        peptideStringIsoleucineReplaceVsIsAlsoDecoy.insert(tdcp.peptideStringWithMods().replace('I', 'L'), false);
    }

    QVector<TargetDecoyCandidatePair*> targetDecoyCandidatePairsPntrs;
    e = getTargetDecoyCandidatePairPointers(&targetDecoyCandidatePairsPntrs); ree;

    QVector<QVector<TargetDecoyCandidatePair*>> targetDecoyCandidatePairsPntrsTranched;
    e = ParallelUtils::trancheVectorForParallelization(
        targetDecoyCandidatePairsPntrs,
        m_pythiaParameters.threadCount,
        &targetDecoyCandidatePairsPntrsTranched
        ); ree;

    const auto manglerLogicBinder = std::bind(
        mangleLogic,
        peptideStringIsoleucineReplaceVsIsAlsoDecoy,
        std::placeholders::_1
        );

    QFuture<int> futures = QtConcurrent::mapped(
        targetDecoyCandidatePairsPntrsTranched,
        manglerLogicBinder
        );
    futures.waitForFinished();

    int modified = 0;
    for (int result : futures) {
        modified += result;
    }

    qDebug() << qPrintable(S_GLOBAL_TIMER.elapsed()) << modified << "Sequences were found to have decoys that were also targets and were modified!!!!" << et.elapsed() << "mSec";

    ERR_RETURN
}

namespace {

    void logic(
        PythiaParameters pythiaParameters,
        QVector<TargetDecoyCandidatePair*> &targetDecoyCandidatePairs
        ) {

        const auto terminatorLogic = [pythiaParameters](TargetDecoyCandidatePair *tdcp) {
            const int peptideStringsize = tdcp->peptideString().size();
            return !(pythiaParameters.peptideLengthMin <= peptideStringsize && peptideStringsize <= pythiaParameters.peptideLengthMax);
        };
        const auto terminator = std::remove_if(
            targetDecoyCandidatePairs.begin(),
            targetDecoyCandidatePairs.end(),
            terminatorLogic
            );

        targetDecoyCandidatePairs.erase(terminator, targetDecoyCandidatePairs.end());
    }

}//namespace
Err TargetDecoyCandidatePairManager::getTargetDecoyCandidatePairPointers(QVector<TargetDecoyCandidatePair*> *targetDecoyCandidatePairsPntrs) {

    ERR_INIT
    e = ErrorUtils::isNotEmpty(m_targetDecoyCandidatePairs); ree;
    const int n = m_targetDecoyCandidatePairs.size();
    targetDecoyCandidatePairsPntrs->resize(n);
    TargetDecoyCandidatePair **dst = targetDecoyCandidatePairsPntrs->data();
    TargetDecoyCandidatePair *src = m_targetDecoyCandidatePairs.data();
    for (int i = 0; i < n; ++i) {
        dst[i] = &src[i];
    }

    ERR_RETURN
}

void TargetDecoyCandidatePairManager::clearParallel() {
    const int n = m_targetDecoyCandidatePairs.size();
    if (n >= 32768) {
        const int chunks = qBound(1, ParallelUtils::globalThreadPoolThreadCount(), n);
        const int chunkSize = (n + chunks - 1) / chunks;
        QVector<QFuture<void>> futs;
        futs.reserve(chunks);
        for (int c = 0; c < chunks; ++c) {
            const int start = c * chunkSize;
            const int end = std::min(n, start + chunkSize);
            if (start >= end) break;
            futs.push_back(QtConcurrent::run([this, start, end]() {
                for (int i = start; i < end; ++i) {
                    m_targetDecoyCandidatePairs[i] = TargetDecoyCandidatePair();
                }
            }));
        }
        for (auto &f : futs) f.waitForFinished();
    }
    QVector<TargetDecoyCandidatePair>().swap(m_targetDecoyCandidatePairs);
}

Err TargetDecoyCandidatePairManager::peptideStringWithModsFromPeptideSequenceChargeKey(
        const PeptideSequenceChargeKey &peptideSequenceChargeKey,
        PeptideStringWithMods *peptideStringWithMods,
        int *charge
        ){

    ERR_INIT

    const int expectedSplitSize = 2;

    const QStringList peptideSequenceChargeKeySplit = peptideSequenceChargeKey.split(
            S_GLOBAL_SETTINGS.MODIFICATION_INTERNAL_SEP,
            Qt::SkipEmptyParts
    );

    e = ErrorUtils::isEqual(
            peptideSequenceChargeKeySplit.size(),
            expectedSplitSize
            ); ree;

    *peptideStringWithMods = PeptideStringWithMods(peptideSequenceChargeKeySplit.front());

    e = ErrorUtils::toInt(
            peptideSequenceChargeKeySplit.back(),
            charge
    ); ree

    ERR_RETURN
}

bool TargetDecoyCandidatePairManager::isInit() const {
    return !m_targetDecoyCandidatePairs.empty();
}

int TargetDecoyCandidatePairManager::targetsCount() const {
    return m_targetDecoyCandidatePairs.size();
}
