// End-to-end pipeline: dedupe -> index -> overlaps -> graph -> layout -> consensus -> variants.
#pragma once

#include <string>
#include <vector>

#include "mutations.h"
#include "stats.h"
#include "utils.h"

namespace dna {

struct Contig {
    std::string name;
    std::string seq;
};

struct AssemblyResult {
    std::vector<Contig> contigs;       // longest first
    std::vector<Variant> variants;     // reference differences + pileup minor alleles
    Stats stats;
};

// Reconstructs the genome from `reads`. NOTE: unique reads are moved out of `reads`
// (it is left in an unspecified state) to avoid copying large inputs.
// `ref` / `truth` are optional and only used for evaluation and variant coordinates.
AssemblyResult assembleReads(std::vector<Read>& reads, const Params& p, const std::string* ref = nullptr,
                             const std::vector<Variant>* truth = nullptr);

}  // namespace dna
