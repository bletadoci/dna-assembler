// Synthetic data generator: reference genome, planted variants, noisy reads.
#pragma once

#include <string>
#include <vector>

#include "mutations.h"
#include "utils.h"

namespace dna {

struct SimParams {
    size_t genomeLen = 100000;
    size_t numReads = 0;        // 0 = derive from coverage
    double coverage = 30.0;
    int readLenMean = 150;
    int readLenSd = 25;
    int readLenMin = 60;
    double subRate = 0.008;     // substitution errors per base
    double insRate = 0.001;     // insertion errors per base
    double delRate = 0.001;     // deletion errors per base
    double mutRate = 0.001;     // fixed variants per base (sample vs reference)
    double hetFrac = 0.0;       // fraction of reads from a subpopulation haplotype
    double hetMutRate = 0.0005; // extra variants carried only by the subpopulation
    double dupRate = 0.02;      // duplicated reads
    int repeats = 2;            // planted repeats
    int repeatLen = 120;
    bool uneven = true;         // uneven coverage
    bool qualities = true;
    uint64_t seed = 1;
};

struct SimData {
    std::string ref;
    std::vector<Read> reads;
    std::vector<Variant> truth;  // in reference coordinates
};

SimData simulate(const SimParams& p);
bool writeSimData(const std::string& prefix, const SimData& d, bool qualities);

}  // namespace dna
