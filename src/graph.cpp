#include "graph.h"

#include <algorithm>

using namespace std;

namespace dna {

void OverlapGraph::build(const vector<OverlapRec>& ovs, const vector<uint32_t>& lens,
                         const vector<uint8_t>& contained) {
    lens_ = lens;
    const size_t nodes = lens.size() * 2;
    struct Tmp {
        uint32_t u, v;
        int32_t d;
        float score;
    };
    vector<Tmp> tmp;
    tmp.reserve(ovs.size() * 2);
    for (const auto& o : ovs) {
        if (contained[o.a] || contained[o.b]) continue;
        uint32_t u, v;
        int32_t off;
        if (o.d >= 0) {
            u = 2 * o.a;
            v = 2 * o.b + o.rc;
            off = o.d;
        } else {
            u = 2 * o.b + o.rc;
            v = 2 * o.a;
            off = -o.d;
        }
        const int32_t lu = (int32_t)lens[u >> 1], lv = (int32_t)lens[v >> 1];
        const float score = (float)(lu - off) * o.identity;
        tmp.push_back({u, v, off, score});
        tmp.push_back({v ^ 1, u ^ 1, off + lv - lu, score});
    }
    offsets_.assign(nodes + 1, 0);
    for (const auto& t : tmp) offsets_[t.u + 1]++;
    for (size_t i = 0; i < nodes; i++) offsets_[i + 1] += offsets_[i];
    edges_.resize(tmp.size());
    vector<uint64_t> fill(offsets_.begin(), offsets_.end() - 1);
    for (const auto& t : tmp) edges_[fill[t.u]++] = {t.v, t.d, t.score};
    for (size_t u = 0; u < nodes; u++)
        sort(edges_.begin() + offsets_[u], edges_.begin() + offsets_[u + 1],
                  [](const Edge& a, const Edge& b) { return a.d < b.d; });
    dropped_.assign(edges_.size(), 0);
    keptEdges_ = edges_.size();
}

size_t OverlapGraph::reduceTransitive(int fuzz) {
    const size_t nodes = numNodes();
    vector<uint64_t> mark(nodes, 0);
    size_t removed = 0;
    for (size_t u = 0; u < nodes; u++) {
        const uint64_t b = offsets_[u], e = offsets_[u + 1];
        if (e - b < 2) continue;
        for (uint64_t i = b; i < e; i++) mark[edges_[i].to] = i + 1;
        for (uint64_t i = b; i < e; i++) {
            const uint32_t v = edges_[i].to;
            const int32_t duv = edges_[i].d;
            for (uint64_t j = offsets_[v]; j < offsets_[v + 1]; j++) {
                const uint64_t m = mark[edges_[j].to];
                if (!m) continue;
                const int32_t duw = edges_[m - 1].d;
                if (abs(duv + edges_[j].d - duw) <= fuzz && duw > duv && !dropped_[m - 1]) {
                    dropped_[m - 1] = 1;
                    removed++;
                }
            }
        }
        for (uint64_t i = b; i < e; i++) mark[edges_[i].to] = 0;
    }
    keptEdges_ = edges_.size() - removed;
    return removed;
}

bool OverlapGraph::linked(uint32_t a, uint32_t b) const {
    for (uint64_t i = offsets_[a]; i < offsets_[a + 1]; i++)
        if (edges_[i].to == b) return true;
    for (uint64_t i = offsets_[b]; i < offsets_[b + 1]; i++)
        if (edges_[i].to == a) return true;
    return false;
}

bool OverlapGraph::isFork(size_t u, double forkRatio) const {
    float top = 0;
    for (uint64_t i = offsets_[u]; i < offsets_[u + 1]; i++)
        if (!dropped_[i]) top = max(top, edges_[i].score);
    vector<uint32_t> rivals;
    for (uint64_t i = offsets_[u]; i < offsets_[u + 1]; i++)
        if (!dropped_[i] && edges_[i].score >= forkRatio * top) rivals.push_back(edges_[i].to);
    for (size_t i = 0; i < rivals.size(); i++)
        for (size_t j = i + 1; j < rivals.size(); j++)
            if (!linked(rivals[i], rivals[j])) return true;
    return false;
}

void OverlapGraph::selectBestOverlaps(double ambiguity, double forkRatio) {
    const size_t nodes = numNodes();
    vector<int64_t> best(nodes, -1);
    ambiguous_ = 0;
    for (size_t u = 0; u < nodes; u++) {
        float b1 = -1, b2 = -1;
        for (uint64_t i = offsets_[u]; i < offsets_[u + 1]; i++) {
            if (dropped_[i]) continue;
            const float s = edges_[i].score;
            if (s > b1 || (s == b1 && best[u] >= 0 && edges_[i].to < edges_[best[u]].to)) {
                b2 = max(b1, b2);
                b1 = s;
                best[u] = (int64_t)i;
            } else if (s > b2) {
                b2 = s;
            }
        }
        if (best[u] >= 0 && b2 >= ambiguity * b1) ambiguous_++;
    }
    next_.assign(nodes, -1);
    nextD_.assign(nodes, 0);
    links_ = 0;
    struct Cand {
        float score;
        uint32_t u;
        uint64_t idx;
    };
    vector<Cand> cands;
    for (size_t u = 0; u < nodes; u++)
        for (uint64_t i = offsets_[u]; i < offsets_[u + 1]; i++)
            if (!dropped_[i] && (edges_[i].to >> 1) != (u >> 1)) cands.push_back({edges_[i].score, (uint32_t)u, i});
    sort(cands.begin(), cands.end(), [&](const Cand& a, const Cand& b) {
        if (a.score != b.score) return a.score > b.score;
        if (edges_[a.idx].d != edges_[b.idx].d) return edges_[a.idx].d < edges_[b.idx].d;
        return a.idx < b.idx;
    });
    vector<uint32_t> parent(nodes / 2);
    for (size_t i = 0; i < parent.size(); i++) parent[i] = (uint32_t)i;
    auto find = [&](uint32_t x) {
        while (parent[x] != x) {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        return x;
    };
    vector<uint8_t> fork(nodes);
    for (size_t u = 0; u < nodes; u++) fork[u] = isFork(u, forkRatio);
    for (const Cand& c : cands) {
        const uint32_t u = c.u, v = edges_[c.idx].to;
        auto weak = [&](uint32_t x) { return best[x] >= 0 && c.score < forkRatio * edges_[best[x]].score; };
        if (fork[u] || fork[v ^ 1] || weak(u) || weak(v ^ 1)) continue;
        if (next_[u] >= 0 || next_[v ^ 1] >= 0) continue;
        const uint32_t ru = find(u >> 1), rv = find(v >> 1);
        if (ru == rv) continue;
        parent[ru] = rv;
        next_[u] = (int32_t)v;
        nextD_[u] = edges_[c.idx].d;
        next_[v ^ 1] = (int32_t)(u ^ 1);
        nextD_[v ^ 1] = edges_[c.idx].d + (int32_t)lens_[v >> 1] - (int32_t)lens_[u >> 1];
        links_++;
    }
}
}
