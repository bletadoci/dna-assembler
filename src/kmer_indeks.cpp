#include "kmer_indeks.h"

#include <algorithm>
#include <deque>

using namespace std;

namespace dna {

void computeMinimizers(const string& s, int k, int w, vector<Minimizer>& out) {
    out.clear();
    const int n = (int)s.size();
    if (n < k) return;
    const uint64_t mask = (k >= 32) ? ~0ULL : ((1ULL << (2 * k)) - 1);
    uint64_t fwd = 0, rev = 0;
    int valid = 0;

    struct Km {
        uint64_t h;
        int pos;
        uint8_t strand;
        bool ok;
    };
    deque<Km> win;
    int kmerIdx = 0;
    int lastPos = -1;
    for (int i = 0; i < n; i++) {
        int c = baseCode(s[i]);
        if (c < 0) c = 0;
        fwd = ((fwd << 2) | (uint64_t)c) & mask;
        rev = (rev >> 2) | ((uint64_t)(3 - c) << (2 * (k - 1)));
        if (++valid < k) continue;
        Km km;
        km.pos = i - k + 1;
        km.ok = fwd != rev;
        km.strand = fwd <= rev ? 0 : 1;
        km.h = mix64(fwd <= rev ? fwd : rev);
        if (!km.ok) km.h = ~0ULL;
        while (!win.empty() && win.back().h > km.h) win.pop_back();
        win.push_back(km);
        kmerIdx++;
        while (win.front().pos <= km.pos - w) win.pop_front();
        if (kmerIdx >= w) {
            const Km& m = win.front();
            if (m.ok && m.pos != lastPos) {
                out.push_back({m.h, (uint32_t)m.pos, m.strand});
                lastPos = m.pos;
            }
        }
    }
}

void KmerIndex::build(size_t n, const function<const string&(size_t)>& get, const Params& p) {
    lens_.resize(n);
    const int threads = resolveThreads(p.threads);
    vector<vector<Seed>> local(threads);
    vector<vector<Minimizer>> scratch(threads);
    parallelFor(n, threads, [&](size_t b, size_t e, int tid) {
        for (size_t i = b; i < e; i++) {
            const string& s = get(i);
            lens_[i] = (uint32_t)s.size();
            computeMinimizers(s, p.k, p.w, scratch[tid]);
            for (const auto& m : scratch[tid]) local[tid].push_back({m.h, (uint32_t)i, (m.pos << 1) | m.strand});
        }
    });
    size_t total = 0;
    for (auto& v : local) total += v.size();
    seeds_.clear();
    seeds_.reserve(total);
    for (auto& v : local) {
        seeds_.insert(seeds_.end(), v.begin(), v.end());
        vector<Seed>().swap(v);
    }
    sort(seeds_.begin(), seeds_.end(), [](const Seed& a, const Seed& b) {
        return a.h != b.h ? a.h < b.h : (a.target != b.target ? a.target < b.target : a.ps < b.ps);
    });
}

size_t KmerIndex::typicalOccurrence() const {
    vector<size_t> runs;
    size_t shared = 0;
    for (size_t i = 0, j = 0; i < seeds_.size(); i = j) {
        while (j < seeds_.size() && seeds_[j].h == seeds_[i].h) j++;
        if (j - i < 2) continue;
        runs.push_back(j - i);
        shared += j - i;
    }
    sort(runs.begin(), runs.end());
    size_t seen = 0;
    for (const size_t run : runs) {
        seen += run;
        if (seen * 2 >= shared) return run;
    }
    return 0;
}

void KmerIndex::query(const string& q, int64_t minTarget, const Params& p, vector<Hit>& out,
                      vector<Minimizer>& mz) const {
    out.clear();
    computeMinimizers(q, p.k, p.w, mz);
    struct Raw {
        uint32_t target;
        uint8_t rc;
        int32_t diag;
    };
    thread_local vector<Raw> raw;
    raw.clear();
    for (const auto& m : mz) {
        auto lo = lower_bound(seeds_.begin(), seeds_.end(), m.h,
                                   [](const Seed& s, uint64_t h) { return s.h < h; });
        const auto hi = upper_bound(lo, seeds_.end(), m.h,
                                    [](uint64_t h, const Seed& s) { return h < s.h; });
        if ((int)(hi - lo) > p.maxOcc) continue;
        for (auto it = lo; it != hi; ++it) {
            if ((int64_t)it->target <= minTarget) continue;
            const int32_t tpos = (int32_t)(it->ps >> 1);
            const uint8_t tstrand = it->ps & 1;
            const bool same = tstrand == m.strand;
            const int32_t tlen = (int32_t)lens_[it->target];
            int32_t diag;
            if (same) diag = (int32_t)m.pos - tpos;
            else diag = (int32_t)m.pos - (tlen - p.k - tpos);
            raw.push_back({it->target, (uint8_t)(!same), diag});
        }
    }
    if (raw.empty()) return;
    sort(raw.begin(), raw.end(), [](const Raw& a, const Raw& b) {
        if (a.target != b.target) return a.target < b.target;
        if (a.rc != b.rc) return a.rc < b.rc;
        return a.diag < b.diag;
    });

    size_t i = 0;
    while (i < raw.size()) {
        const uint32_t target = raw[i].target;
        Hit best{target, 0, false, 0};
        while (i < raw.size() && raw[i].target == target) {
            const uint8_t rc = raw[i].rc;
            size_t j = i;
            size_t start = i;
            while (j < raw.size() && raw[j].target == target && raw[j].rc == rc) {
                if (j > start && raw[j].diag - raw[j - 1].diag > p.clusterGap) {
                    uint16_t cnt = (uint16_t)min<size_t>(65535, j - start);
                    if (cnt > best.hits) best = {target, raw[start + (j - start) / 2].diag, rc != 0, cnt};
                    start = j;
                }
                j++;
            }
            uint16_t cnt = (uint16_t)min<size_t>(65535, j - start);
            if (cnt > best.hits) best = {target, raw[start + (j - start) / 2].diag, rc != 0, cnt};
            i = j;
        }
        if (best.hits >= p.minHits) out.push_back(best);
    }
}

}
