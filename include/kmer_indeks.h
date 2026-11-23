// Minimizer k-mer index: candidate overlap generation without all-pairs comparison.
#pragma once

#include <cstdint>
#include <functional>
#include <string>
#include <utility>
#include <vector>

#include "utils.h"

namespace dna {

struct Minimizer {
    uint64_t h;      // hash of the canonical k-mer
    uint32_t pos;    // start of the k-mer in the sequence
    uint8_t strand;  // 0 if the forward k-mer is canonical, 1 if its reverse complement is
};

// Canonical minimizers of s (window of w consecutive k-mers). Palindromic k-mers are skipped.
void computeMinimizers(const std::string& s, int k, int w, std::vector<Minimizer>& out);

struct Seed {
    uint64_t h;
    uint32_t target;
    uint32_t ps;  // pos << 1 | strand
};

// A consistent group of shared minimizers between a query and one indexed sequence.
// `diag` = start of the target (reverse-complemented if rc) relative to the query start.
struct Hit {
    uint32_t target;
    int32_t diag;
    bool rc;
    uint16_t hits;
};

class KmerIndex {
public:
    // Indexes n sequences obtained through `get(i)`.
    void build(size_t n, const std::function<const std::string&(size_t)>& get, const Params& p);

    // Finds, for each target with id > minTarget, the best consistent seed cluster.
    // `rawCount` receives the number of raw seed hits examined.
    void query(const std::string& q, int64_t minTarget, const Params& p, std::vector<Hit>& out,
               std::vector<Minimizer>& mzScratch) const;

    size_t numSeeds() const { return seeds_.size(); }
    size_t numSequences() const { return lens_.size(); }
    uint32_t length(size_t i) const { return lens_[i]; }
    size_t memoryBytes() const { return seeds_.capacity() * sizeof(Seed) + lens_.capacity() * 4; }

private:
    std::vector<Seed> seeds_;  // sorted by hash
    std::vector<uint32_t> lens_;
};

}  // namespace dna
