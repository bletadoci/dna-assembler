#pragma once

#include <string>
#include <vector>

#include "mutations.h"
#include "utils.h"

namespace dna {

using namespace std;

struct SimParams {
    size_t genomeLen = 100000;
    size_t numReads = 0;
    double coverage = 30.0;
    int readLenMean = 150;
    int readLenSd = 25;
    int readLenMin = 60;
    double subRate = 0.008;
    double insRate = 0.001;
    double delRate = 0.001;
    double mutRate = 0.001;
    double hetFrac = 0.0;
    double hetMutRate = 0.0005;
    double dupRate = 0.02;
    int repeats = 2;
    int repeatLen = 120;
    bool uneven = true;
    bool qualities = true;
    uint64_t seed = 1;
};

struct SimData {
    string ref;
    vector<Read> reads;
    vector<Variant> truth;
};

SimData simulate(const SimParams& p);
bool writeSimData(const string& prefix, const SimData& d, bool qualities);

}
