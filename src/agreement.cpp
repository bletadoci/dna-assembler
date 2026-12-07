#include "agreement.h"

#include <algorithm>
#include <atomic>
#include <map>
#include <memory>
#include <mutex>

#include "kmer_indeks.h"

namespace dna {

bool alignToContig(const std::string& q, const std::string& C, int x, int W, int maxCost,
                   std::vector<char>& ops, int& startCol, int& cost) {
    const int L = (int)q.size(), lc = (int)C.size();
    const int width = 2 * W + 1;
    const int INF = 1 << 28;
    thread_local std::vector<uint8_t> dir;
    thread_local std::vector<int> prev, cur;
    dir.assign((size_t)(L + 1) * width, 0);
    prev.assign(width + 1, INF);
    cur.assign(width + 1, INF);
    for (int k = 0; k < width; k++) {
        const int c = x - W + k;
        if (c >= 0 && c <= lc) prev[k] = 0;
    }
    for (int i = 1; i <= L; i++) {
        int rowMin = INF;
        for (int k = 0; k < width; k++) {
            const int c = x + i - W + k;
            int best = INF;
            uint8_t d = 0;
            if (c >= 0 && c <= lc) {
                if (c >= 1 && prev[k] < INF) best = prev[k] + (q[i - 1] != C[c - 1]);
                if (k + 1 < width && prev[k + 1] + 1 < best) {
                    best = prev[k + 1] + 1;
                    d = 1;
                }
                if (k > 0 && cur[k - 1] + 1 < best) {
                    best = cur[k - 1] + 1;
                    d = 2;
                }
            }
            cur[k] = best;
            dir[(size_t)i * width + k] = d;
            if (best < rowMin) rowMin = best;
        }
        if (rowMin > maxCost) return false;
        std::swap(prev, cur);
    }
    int bestK = -1, bestCost = INF;
    for (int k = 0; k < width; k++)
        if (prev[k] < bestCost) {
            bestCost = prev[k];
            bestK = k;
        }
    if (bestK < 0 || bestCost > maxCost) return false;
    cost = bestCost;
    ops.clear();
    int i = L, k = bestK;
    while (i > 0) {
        const uint8_t d = dir[(size_t)i * width + k];
        if (d == 0) {
            ops.push_back('M');
            i--;
        } else if (d == 1) {
            ops.push_back('I');
            i--;
            k++;
        } else {
            ops.push_back('D');
            k--;
        }
    }
    startCol = x - W + k;
    std::reverse(ops.begin(), ops.end());
    return true;
}

namespace {

struct Pileup {
    size_t len = 0;
    std::unique_ptr<std::atomic<uint32_t>[]> cnt, wt;  // [col*5 + symbol], symbol 4 = deletion
    void init(size_t n) {
        len = n;
        cnt.reset(new std::atomic<uint32_t>[n * 5]());
        wt.reset(new std::atomic<uint32_t>[n * 5]());
    }
};

struct InsKey {
    uint32_t contig, col;
    std::string seq;
    bool operator<(const InsKey& o) const {
        if (contig != o.contig) return contig < o.contig;
        if (col != o.col) return col < o.col;
        return seq < o.seq;
    }
};

struct Piles {
    std::vector<Pileup> contigs;
    std::mutex insMutex;
    std::map<InsKey, std::pair<uint32_t, uint32_t>> ins;  // (count, weight)
};

void applyAlignment(Piles& piles, uint32_t ci, const std::vector<char>& ops, const std::string& q,
                    const std::string& qual, int startCol) {
    Pileup& pu = piles.contigs[ci];
    int i = 0, c = startCol;
    std::string insSeq;
    uint32_t insW = 0;
    auto flushIns = [&]() {
        if (insSeq.empty()) return;
        if (c > 0) {
            std::lock_guard<std::mutex> lk(piles.insMutex);
            auto& e = piles.ins[{ci, (uint32_t)(c - 1), insSeq}];
            e.first++;
            e.second += insW / (uint32_t)insSeq.size();
        }
        insSeq.clear();
        insW = 0;
    };
    for (char op : ops) {
        if (op == 'I') {
            insSeq += q[i];
            insW += baseWeight(qual, i);
            i++;
            continue;
        }
        flushIns();
        if (op == 'M') {
            const int b = baseCode(q[i]);
            pu.cnt[(size_t)c * 5 + b].fetch_add(1, std::memory_order_relaxed);
            pu.wt[(size_t)c * 5 + b].fetch_add(baseWeight(qual, i), std::memory_order_relaxed);
            i++;
            c++;
        } else {  // 'D'
            pu.cnt[(size_t)c * 5 + 4].fetch_add(1, std::memory_order_relaxed);
            pu.wt[(size_t)c * 5 + 4].fetch_add(baseWeight(qual, i > 0 ? i - 1 : 0), std::memory_order_relaxed);
            c++;
        }
    }
    flushIns();
}

// Maps every read and fills `piles`. mapped[i] = 1 when read i was placed.
size_t mapAndPileup(const std::vector<std::string>& contigs, const std::vector<Read>& reads, const Params& p,
                    Piles& piles, std::vector<uint8_t>& mapped) {
    piles.contigs.resize(contigs.size());
    for (size_t i = 0; i < contigs.size(); i++) piles.contigs[i].init(contigs[i].size());
    mapped.assign(reads.size(), 0);

    KmerIndex index;
    index.build(contigs.size(), [&](size_t i) -> const std::string& { return contigs[i]; }, p);

    std::atomic<size_t> total{0};
    parallelFor(reads.size(), p.threads, [&](size_t b, size_t e, int) {
        std::vector<Hit> hits;
        std::vector<Minimizer> mz;
        std::vector<char> ops;
        std::string rc, rcq;
        size_t local = 0;
        for (size_t r = b; r < e; r++) {
            const Read& rd = reads[r];
            if ((int)rd.seq.size() < p.k) continue;
            index.query(rd.seq, -1, p, hits, mz);
            if (hits.empty()) continue;
            const Hit* best = &hits[0];
            for (const auto& h : hits)
                if (h.hits > best->hits) best = &h;
            const int L = (int)rd.seq.size();
            const int lc = (int)contigs[best->target].size();
            const std::string* q = &rd.seq;
            const std::string* qual = &rd.qual;
            int x;
            if (best->rc) {
                revcompInto(rd.seq, rc);
                rcq.assign(rd.qual.rbegin(), rd.qual.rend());
                q = &rc;
                qual = &rcq;
                x = lc - L + best->diag;
            } else {
                x = -best->diag;
            }
            int startCol, cost;
            if (!alignToContig(*q, contigs[best->target], x, p.mapBand, (int)(p.mapErr * L), ops, startCol, cost))
                continue;
            applyAlignment(piles, best->target, ops, *q, *qual, startCol);
            mapped[r] = 1;
            local++;
        }
        total += local;
    }, 64);
    return total.load();
}

}  // namespace

size_t polishRound(std::vector<std::string>& contigs, const std::vector<Read>& reads, const Params& p) {
    Piles piles;
    std::vector<uint8_t> mapped;
    const size_t nMapped = mapAndPileup(contigs, reads, p, piles, mapped);

    auto insIt = piles.ins.begin();
    for (size_t ci = 0; ci < contigs.size(); ci++) {
        const std::string& old = contigs[ci];
        Pileup& pu = piles.contigs[ci];
        std::string out;
        out.reserve(old.size() + 16);
        std::vector<uint32_t> covOut;
        covOut.reserve(old.size() + 16);
        for (size_t c = 0; c < old.size(); c++) {
            uint32_t cov = 0;
            for (int s = 0; s < 5; s++) cov += pu.cnt[c * 5 + s].load(std::memory_order_relaxed);
            const int d = baseCode(old[c]);
            if (cov == 0) {
                out += old[c];
                covOut.push_back(0);
            } else {
                int best = d;
                uint32_t bw = pu.wt[c * 5 + d].load(std::memory_order_relaxed);
                for (int s = 0; s < 5; s++) {
                    const uint32_t w = pu.wt[c * 5 + s].load(std::memory_order_relaxed);
                    if (w > bw) {
                        bw = w;
                        best = s;
                    }
                }
                if (best != 4) {
                    out += baseChar(best);
                    covOut.push_back(cov);
                }
            }
            // insertions after this column
            std::pair<uint32_t, uint32_t> bestIns{0, 0};
            std::string bestSeq;
            while (insIt != piles.ins.end() && insIt->first.contig == ci && insIt->first.col <= c) {
                if (insIt->first.col == c && insIt->second.first > bestIns.first) {
                    bestIns = insIt->second;
                    bestSeq = insIt->first.seq;
                }
                ++insIt;
            }
            if (bestIns.first * 2 > cov && bestIns.first >= 2) {
                out += bestSeq;
                covOut.insert(covOut.end(), bestSeq.size(), cov);
            }
        }
        // trim ends supported by fewer than 2 reads
        size_t lo = 0, hi = out.size();
        while (lo < hi && covOut[lo] < 2) lo++;
        while (hi > lo && covOut[hi - 1] < 2) hi--;
        if (hi > lo) out = out.substr(lo, hi - lo);
        contigs[ci] = std::move(out);
    }
    return nMapped;
}

size_t variantPass(const std::vector<std::string>& contigs, const std::vector<Read>& reads, const Params& p,
                   std::vector<Variant>& variants, std::vector<uint8_t>& mapped) {
    Piles piles;
    const size_t nMapped = mapAndPileup(contigs, reads, p, piles, mapped);
    variants.clear();
    for (size_t ci = 0; ci < contigs.size(); ci++) {
        const Pileup& pu = piles.contigs[ci];
        const std::string& seq = contigs[ci];
        for (size_t c = 0; c < seq.size(); c++) {
            uint32_t cnt[5], cov = 0;
            for (int s = 0; s < 5; s++) {
                cnt[s] = pu.cnt[c * 5 + s].load(std::memory_order_relaxed);
                cov += cnt[s];
            }
            if (cov < (uint32_t)p.minVarSupport) continue;
            const int d = baseCode(seq[c]);
            for (int s = 0; s < 5; s++) {
                if (s == d || cnt[s] < (uint32_t)p.minVarSupport || cnt[s] < p.minVarFrac * cov) continue;
                Variant v;
                v.source = "pileup";
                v.contig = (int)ci;
                v.cpos = (int64_t)c;
                v.support = (int)cnt[s];
                v.depth = (int)cov;
                v.freq = (double)cnt[s] / cov;
                if (s < 4) {
                    v.type = "SNP";
                    v.ref = std::string(1, seq[c]);
                    v.alt = std::string(1, baseChar(s));
                } else {
                    v.type = "DEL";
                    v.ref = std::string(1, seq[c]);
                    // consecutive deleted columns form one multi-base deletion
                    if (!variants.empty()) {
                        Variant& last = variants.back();
                        if (last.type == "DEL" && last.contig == v.contig &&
                            last.cpos + (int64_t)last.ref.size() == v.cpos) {
                            last.ref += v.ref;
                            last.support = std::min(last.support, v.support);
                            last.freq = (double)last.support / last.depth;
                            continue;
                        }
                    }
                }
                variants.push_back(v);
            }
        }
    }
    for (const auto& kv : piles.ins) {
        const InsKey& key = kv.first;
        const uint32_t n = kv.second.first;
        uint32_t cov = 0;
        for (int s = 0; s < 5; s++)
            cov += piles.contigs[key.contig].cnt[(size_t)key.col * 5 + s].load(std::memory_order_relaxed);
        if (n < (uint32_t)p.minVarSupport || n < p.minVarFrac * cov) continue;
        Variant v;
        v.type = "INS";
        v.source = "pileup";
        v.contig = (int)key.contig;
        v.cpos = (int64_t)key.col + 1;
        v.alt = key.seq;
        v.support = (int)n;
        v.depth = (int)cov;
        v.freq = (double)n / cov;
        variants.push_back(v);
    }
    return nMapped;
}

}  // namespace dna
