// Overlap graph: nodes are read orientations (2*i = forward, 2*i+1 = reverse complement).
#pragma once

#include <cstdint>
#include <vector>

#include "overlap.h"
#include "utils.h"

namespace dna {

struct Edge {
    uint32_t to;
    int32_t d;     // start of `to` relative to the start of the source node
    float score;   // overlap length * identity
};

class OverlapGraph {
public:
    // Builds the graph from dovetail overlaps, skipping contained reads.
    void build(const std::vector<OverlapRec>& ovs, const std::vector<uint32_t>& lens,
               const std::vector<uint8_t>& contained);

    // Myers transitive edge reduction; returns number of edges removed.
    size_t reduceTransitive(int fuzz);

    // Greedily picks edges by score (one successor and predecessor per node); fills next(). Counts ambiguous junctions.
    void selectBestOverlaps(double ambiguity);

    size_t numNodes() const { return offsets_.empty() ? 0 : offsets_.size() - 1; }
    size_t numEdges() const { return edges_.size(); }
    size_t edgesAfterReduction() const { return keptEdges_; }
    size_t ambiguousJunctions() const { return ambiguous_; }
    size_t numLinks() const { return links_; }

    // next[u] = node following u in the layout, or -1.
    const std::vector<int32_t>& next() const { return next_; }
    // prev[v] = node preceding v, or -1 (derived from the reverse-complement twin).
    int32_t prev(uint32_t v) const {
        int32_t t = next_[v ^ 1];
        return t < 0 ? -1 : (t ^ 1);
    }
    // Offset of next[u] relative to u (valid when next[u] >= 0).
    int32_t nextOffset(uint32_t u) const { return nextD_[u]; }

private:
    std::vector<uint64_t> offsets_;
    std::vector<Edge> edges_;
    std::vector<uint8_t> dropped_;  // transitive-reduced flags
    std::vector<int32_t> next_, nextD_;
    size_t keptEdges_ = 0, ambiguous_ = 0, links_ = 0;
    std::vector<uint32_t> lens_;
};

}  // namespace dna
