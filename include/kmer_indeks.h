#pragma once

#include <cstdint>
#include <functional>
#include <string>
#include <utility>
#include <vector>

#include "utils.h"

namespace dna {

using namespace std;

struct Minimizer {
    uint64_t h;
    uint32_t pos;
    uint8_t strand;
};

void computeMinimizers(const string& s, int k, int w, vector<Minimizer>& out);

struct Seed {
    uint64_t h;
    uint32_t target;
    uint32_t ps;
};

struct Hit {
    uint32_t target;
    int32_t diag;
    bool rc;
    uint16_t hits;
};

class KmerIndex {
public:
    void build(size_t n, const function<const string&(size_t)>& get, const Params& p);

    void query(const string& q, int64_t minTarget, const Params& p, vector<Hit>& out,
               vector<Minimizer>& mzScratch) const;

    size_t numSeeds() const { return seeds_.size(); }

    size_t typicalOccurrence() const;

private:
    vector<Seed> seeds_;
    vector<uint32_t> lens_;
};

}
