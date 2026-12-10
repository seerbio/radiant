//
// Created by andrewnichols on 11/15/24.
//

#ifndef LIBRARY_H
#define LIBRARY_H

#include "AminoAcids.h"
#include "ChemConstants.h"
#include "Error.h"
#include "FileReadersLib_Exports.h"
#include "FragLibReaderRow.h"
#include "ParallelUtils.h"
#include "PeptideStringWithMods.h"
#include "Readers.h"
#include "SpecLibStructures.h"

#include <QDebug>
#include <fstream>
#include <iostream>
#include <vector>
#include <string>
#include <regex>
#include <QtConcurrent/QtConcurrent>


using namespace Error;


class FILEREADERSLIB_EXPORTS Entry {

public:
	Peptide target;
	Peptide decoy;
	int entryFlags = 0;
	int proteotypic = 0;
	std::string name;
	int pidIndex = 0;
	float pgQValue = 0.0;
	float ptmQvalue = 1.0;
	float siteConf = 1.0;

	template <class F>
	void read(F &input, int v) {

		target.read(input, v);

		int dc = 0;
		input.read(reinterpret_cast<char*>(&dc), sizeof(int));

		if (dc) {
			decoy.read(input, v);
		}

		int ff = 0;
		int prt = 0;
		input.read(reinterpret_cast<char*>(&ff), sizeof(int));
		input.read(reinterpret_cast<char*>(&prt), sizeof(int));
		entryFlags = ff, proteotypic = prt;
		input.read(reinterpret_cast<char*>(&pidIndex), sizeof(int));
		Readers::readString(input, name);
		if (v <= -3) {
			input.read(reinterpret_cast<char*>(&pgQValue), sizeof(float));
			input.read(reinterpret_cast<char*>(&ptmQvalue), sizeof(float));
			input.read(reinterpret_cast<char*>(&siteConf), sizeof(float));
		}
	}
};


class FILEREADERSLIB_EXPORTS Library {

public:
	std::string name, fastaNames;
	std::vector<Isoform> proteins;
	std::vector<PG> proteinIds;
	std::vector<PG> proteinGroups;
	std::vector<PG> geneGroups;
	std::vector<int> ggIndex;
	std::vector<std::string> precursors;
	std::vector<std::string> names;
	std::vector<std::string> genes;

	std::vector<int> elution_groups;

	double iRTMin = 0.0;
	double iRTMax = 0.0;
	bool genDecoys = true;
	bool genCharges = true;
	bool inferProteotypicity = true;
	bool fromSpeclib = false;

	std::vector<Entry> entries;

	struct EntryConversionResult {
		Err error = eNoError;
		FragLibReaderRow row;
		int droppedFragmentCount = 0;
		bool affectedPrecursor = false;
	};

	static EntryConversionResult convertEntry(
		const Entry &entry,
		const std::string &precursor,
		const QVector<QString> &sharedProteinGroups
		) {
		ERR_INIT
		EntryConversionResult result;

		FragLibReaderRow flrr;
		flrr.proteinGroups = sharedProteinGroups.at(entry.pidIndex);

		QString specLibPeptide = QString::fromStdString(precursor);
		const QChar specLibPeptideCharge = specLibPeptide.back();
		specLibPeptide.chop(1);
		const PeptideString peptideString = PeptideStringWithMods(specLibPeptide).removeUniModChars();
		flrr.sequenceValidated = AminoAcids::validPeptideSequence(peptideString) ? 1 : -1;
		specLibPeptide += '|' + specLibPeptideCharge;

		flrr.peptideSequenceChargeKey = specLibPeptide;
		e = ErrorUtils::toInt(QString(specLibPeptideCharge), &flrr.precursorCharge); rree;
		flrr.iM = entry.target.iIM;
		flrr.iRT = entry.target.iRT;
		flrr.isDecoy = false;

		const int fragmentsSize = static_cast<int>(entry.target.fragments.size());
		flrr.intensityVals.reserve(fragmentsSize);
		flrr.mzVals.reserve(fragmentsSize);
		flrr.mass = (entry.target.mz * static_cast<float>(flrr.precursorCharge))
			- (ChemConstants::PROTON * flrr.precursorCharge);

		const QString sep = S_GLOBAL_SETTINGS.SEPARATOR;
		QString ionLabelsJoined;
		ionLabelsJoined.reserve(fragmentsSize * 5);
		const int peptideLen = peptideString.size();
		for (int fragmentIndex = 0; fragmentIndex < fragmentsSize; ++fragmentIndex) {
			const Product &fragment = entry.target.fragments.at(fragmentIndex);
			const float intensityVal = fragment.height;
			if (fragment.charge > flrr.precursorCharge) {
				result.droppedFragmentCount++;
				result.affectedPrecursor = true;
			}
			if (fragment.charge > flrr.precursorCharge || intensityVal < 0.01f) {
				continue;
			}

			const int ionTypeInt = static_cast<int>(static_cast<unsigned int>(fragment.type));
			if (ionTypeInt < 1 || ionTypeInt > 2) {
				result.error = eValueError;
				return result;
			}

			flrr.mzVals.push_back(fragment.mz);
			flrr.intensityVals.push_back(intensityVal);

			if (!ionLabelsJoined.isEmpty()) {
				ionLabelsJoined.append(sep);
			}
			const int ionIndex = (ionTypeInt == 1)
				? static_cast<int>(static_cast<unsigned int>(fragment.index))
				: (peptideLen - static_cast<int>(static_cast<unsigned int>(fragment.index)));
			ionLabelsJoined.append(QLatin1Char(ionTypeInt == 1 ? 'b' : 'y'));
			ionLabelsJoined.append(QString::number(ionIndex));
			const unsigned int ionCharge = static_cast<unsigned int>(fragment.charge);
			if (ionCharge > 1) {
				ionLabelsJoined.append(QLatin1Char('^'));
				ionLabelsJoined.append(QString::number(static_cast<int>(ionCharge)));
			}
		}
		flrr.ionLabels = std::move(ionLabelsJoined);
		result.error = e;
		result.row = std::move(flrr);
		return result;
	}

	static Err extractIonLabel(
		unsigned int ionIndexRaw,
		unsigned int ionTypeInt,
		unsigned int ionCharge,
		unsigned int ionLoss,
		int peptideLen,
		IonLabel *ionLabel
		) {

		ERR_INIT

		e = ErrorUtils::isWithinRange(
			static_cast<int>(ionTypeInt),
			1, 2,
			ErrorUtilsParam::IncludeThreshold,
			eValueError
			); ree;

		// e = ErrorUtils::isEqual(static_cast<int>(ionLoss), 0); ree;

		const QChar ionType = ionTypeInt == 1 ? 'b' : 'y';
		const int ionIndex = ionTypeInt == 1 ? ionIndexRaw : peptideLen - ionIndexRaw;

		IonLabel ionLabelLocal = ionType + QString::number(ionIndex);
		ionLabelLocal = ionCharge > 1 ? ionLabelLocal + '^' + QString::number(static_cast<int>(ionCharge)) : ionLabelLocal;

		*ionLabel = ionLabelLocal;

		ERR_RETURN;
	}

	template<class F>
	Err read(
		F &input,
		QList<FragLibReaderRow> *fragLibReaderRows
		) {

		ERR_INIT

		int gd = 0;
		int gc = 0;
		int ip = 0;
		int version = 0;

		input.read(reinterpret_cast<char*>(&version), sizeof(int));
		if (version >= 0) gd = version;
		else input.read(reinterpret_cast<char*>(&gd), sizeof(int));

		if (version < -3) {
			std::cout << "ERROR: version is not supported" << -version << std::endl;
			rrr(eFileError);
		}

		input.read(reinterpret_cast<char*>(&gc), sizeof(int));
		input.read(reinterpret_cast<char*>(&ip), sizeof(int));
		genDecoys = gd;
		genCharges = gc;
		inferProteotypicity = ip;

		Readers::readString(input, name);
		Readers::readString(input, fastaNames);
		Readers::readArray(input, proteins);
		Readers::readArray(input, proteinIds);
		Readers::readStrings(input, precursors);
		Readers::readStrings(input, names);
		Readers::readStrings(input, genes);
		input.read(reinterpret_cast<char*>(&iRTMin), sizeof(double));
		input.read(reinterpret_cast<char*>(&iRTMax), sizeof(double));
		Readers::readArray(input, entries, version);

		if (version <= -1 && input.peek() != std::char_traits<char>::eof()) {
			Readers::readVector(input, elution_groups);
		}

		const int numEntries = static_cast<int>(entries.size());
		QVector<QString> sharedProteinGroups(static_cast<int>(proteinIds.size()));
		for (int p = 0; p < static_cast<int>(proteinIds.size()); ++p) {
			sharedProteinGroups[p] = QString::fromStdString(proteinIds[static_cast<size_t>(p)].names);
		}

		fragLibReaderRows->reserve(numEntries);
		if (numEntries > 0) {
			const int numChunks = qBound(1, ParallelUtils::globalThreadPoolThreadCount(), numEntries);
			const int chunkSize = (numEntries + numChunks - 1) / numChunks;
			std::vector<Err> chunkErrs(static_cast<size_t>(numChunks), eNoError);
			std::vector<int> chunkDropped(static_cast<size_t>(numChunks), 0);
			std::vector<int> chunkAffected(static_cast<size_t>(numChunks), 0);
			std::vector<std::vector<FragLibReaderRow>> chunkRows(static_cast<size_t>(numChunks));

			QVector<QFuture<void>> futs;
			futs.reserve(numChunks);
			for (int c = 0; c < numChunks; ++c) {
				const int start = c * chunkSize;
				const int end = std::min(numEntries, start + chunkSize);
				if (start >= end) {
					break;
				}
				futs.push_back(QtConcurrent::run([&, c, start, end]() {
					auto &outVec = chunkRows[static_cast<size_t>(c)];
					outVec.reserve(static_cast<size_t>(end - start));
					int droppedLocal = 0;
					int affectedLocal = 0;
					for (int idx = start; idx < end; ++idx) {
						EntryConversionResult res = convertEntry(
							entries[static_cast<size_t>(idx)],
							precursors[static_cast<size_t>(idx)],
							sharedProteinGroups
							);
						if (res.error != eNoError) {
							chunkErrs[static_cast<size_t>(c)] = res.error;
							return;
						}
						droppedLocal += res.droppedFragmentCount;
						if (res.affectedPrecursor) {
							++affectedLocal;
						}
						outVec.push_back(std::move(res.row));
					}
					chunkDropped[static_cast<size_t>(c)] = droppedLocal;
					chunkAffected[static_cast<size_t>(c)] = affectedLocal;
				}));
			}
			for (auto &f : futs) {
				f.waitForFinished();
			}

			// Release raw binary library arrays before appending to QList so peaks don't stack
			std::vector<Entry>().swap(entries);
			std::vector<std::string>().swap(precursors);

			int droppedFragmentCount = 0;
			int affectedPrecursorCount = 0;
			for (int c = 0; c < numChunks; ++c) {
				e = chunkErrs[static_cast<size_t>(c)]; ree;
				droppedFragmentCount += chunkDropped[static_cast<size_t>(c)];
				affectedPrecursorCount += chunkAffected[static_cast<size_t>(c)];
				auto &outVec = chunkRows[static_cast<size_t>(c)];
				for (FragLibReaderRow &row : outVec) {
					fragLibReaderRows->push_back(std::move(row));
				}
				std::vector<FragLibReaderRow>().swap(outVec);
			}

			if (droppedFragmentCount > 0) {
				qWarning() << qPrintable(S_GLOBAL_TIMER.elapsed())
				           << "Dropped"
				           << droppedFragmentCount
				           << "fragments across"
				           << affectedPrecursorCount
				           << "precursors because fragment charge exceeded precursor charge while reading speclib";
			}
		}

		ERR_RETURN
	}
};


#endif //LIBRARY_H
