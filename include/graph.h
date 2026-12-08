#pragma once

#include <cstdint>
#include <vector>

#include "overlap.h"
#include "utils.h"

namespace dna {

using namespace std;

struct Edge {
    uint32_t to;
    int32_t d;
    float score;
};

class OverlapGraph {
public:
    void build(const vector<OverlapRec>& ovs, const vector<uint32_t>& lens,
               const vector<uint8_t>& contained);

    size_t reduceTransitive(int fuzz);

    void selectBestOverlaps(double ambiguity, double forkRatio);

    size_t numNodes() const { return offsets_.empty() ? 0 : offsets_.size() - 1; }
    size_t numEdges() const { return edges_.size(); }
    size_t edgesAfterReduction() const { return keptEdges_; }
    size_t ambiguousJunctions() const { return ambiguous_; }
    size_t numLinks() const { return links_; }

    const vector<int32_t>& next() const { return next_; }
    int32_t prev(uint32_t v) const {
        int32_t t = next_[v ^ 1];
        return t < 0 ? -1 : (t ^ 1);
    }
    int32_t nextOffset(uint32_t u) const { return nextD_[u]; }

private:
    bool linked(uint32_t a, uint32_t b) const;
    bool isFork(size_t u, double forkRatio) const;

    vector<uint64_t> offsets_;
    vector<Edge> edges_;
    vector<uint8_t> dropped_;
    vector<int32_t> next_, nextD_;
    size_t keptEdges_ = 0, ambiguous_ = 0, links_ = 0;
    vector<uint32_t> lens_;
};

}
