// Consensus building: maps reads back onto contigs, votes per column, corrects
// sequencing errors, and reports minor alleles as candidate variants.
#pragma once

#include <string>
#include <vector>

#include "mutations.h"
#include "utils.h"

namespace dna {

// One consensus round: map all reads, pile up, rebuild every contig (errors, indels,
// low-coverage ends). Returns the number of reads that mapped.
size_t polishRound(std::vector<std::string>& contigs, const std::vector<Read>& reads, const Params& p);

// Maps all reads to the (final) contigs without changing them and reports columns where a
// minority allele is supported by >= minVarSupport reads and >= minVarFrac of the coverage.
// `mapped[i]` is set when read i mapped. Returns the number of mapped reads.
size_t variantPass(const std::vector<std::string>& contigs, const std::vector<Read>& reads, const Params& p,
                   std::vector<Variant>& variants, std::vector<uint8_t>& mapped);

// Banded semi-global alignment of q against contig C near column x (exposed for tests).
// ops: 'M' (aligned pair), 'I' (extra read base), 'D' (skipped contig base).
bool alignToContig(const std::string& q, const std::string& C, int x, int band, int maxCost,
                   std::vector<char>& ops, int& startCol, int& cost);

}  // namespace dna
