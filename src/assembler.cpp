#include "assembler.h"

#include <algorithm>
#include <atomic>
#include <memory>
#include <unordered_map>

#include "agreement.h"
#include "graph.h"
#include "kmer_indeks.h"
#include "overlap.h"

namespace dna {

namespace {

uint64_t hashSeq(const std::string& s) {
    uint64_t h = 1469598103934665603ULL;
    for (char c : s) h = (h ^ (uint8_t)c) * 1099511628211ULL;
    return mix64(h);
}

std::string orientedSeq(const std::vector<Read>& U, uint32_t node) {
    return (node & 1) ? revcomp(U[node >> 1].seq) : U[node >> 1].seq;
}

}  // namespace

AssemblyResult assembleReads(std::vector<Read>& reads, const Params& p, const std::string* ref,
                             const std::vector<Variant>* truth) {
    AssemblyResult res;
    Stats& st = res.stats;
    Timer total, stage;
    st.readsTotal = reads.size();
    st.naivePairs = reads.size() * (reads.size() ? reads.size() - 1 : 0) / 2;

    // ---- 1. remove exact duplicates (also reverse-complement duplicates)
    std::vector<Read> U;
    std::vector<uint32_t> weight;  // 1 + number of duplicates folded into this read
    {
        std::unordered_map<uint64_t, uint32_t> seen;
        seen.reserve(reads.size() * 2);
        U.reserve(reads.size());
        std::string rc;
        for (auto& r : reads) {
            if (r.seq.empty()) continue;
            revcompInto(r.seq, rc);
            const uint64_t h = std::min(hashSeq(r.seq), hashSeq(rc));
            auto it = seen.find(h);
            if (it != seen.end()) {
                weight[it->second]++;
                st.duplicatesRemoved++;
                continue;
            }
            seen.emplace(h, (uint32_t)U.size());
            U.push_back(std::move(r));
            weight.push_back(1);
        }
        reads.clear();
    }
    st.readsUnique = U.size();
    const size_t n = U.size();
    if (n == 0) return res;

    // ---- 2. k-mer index
    KmerIndex index;
    index.build(n, [&](size_t i) -> const std::string& { return U[i].seq; }, p);
    st.seeds = index.numSeeds();
    st.tIndex = stage.lap();

    // ---- 3. candidate generation + approximate overlaps
    const int threads = resolveThreads(p.threads);
    std::vector<std::vector<OverlapRec>> localOvs(threads);
    std::unique_ptr<std::atomic<uint8_t>[]> containedA(new std::atomic<uint8_t>[n]());
    std::atomic<size_t> candidates{0}, accepted{0};
    std::vector<double> sumIdentity(threads, 0), sumLen(threads, 0);
    parallelFor(n, threads, [&](size_t b, size_t e, int tid) {
        std::vector<Hit> hits;
        std::vector<Minimizer> mz;
        std::string rc;
        size_t cand = 0, acc = 0;
        for (size_t i = b; i < e; i++) {
            const std::string& A = U[i].seq;
            index.query(A, (int64_t)i, p, hits, mz);
            for (const Hit& h : hits) {
                cand++;
                const std::string& B = U[h.target].seq;
                const std::string* Bp = &B;
                if (h.rc) {
                    revcompInto(B, rc);
                    Bp = &rc;
                }
                const OvResult r = alignOverlap(A, *Bp, h.diag, p);
                if (r.kind == OvKind::None) continue;
                acc++;
                sumIdentity[tid] += r.identity;
                sumLen[tid] += r.len;
                if (r.kind == OvKind::BContainedInA) containedA[h.target].store(1, std::memory_order_relaxed);
                else if (r.kind == OvKind::AContainedInB) containedA[i].store(1, std::memory_order_relaxed);
                else localOvs[tid].push_back({(uint32_t)i, h.target, h.diag, r.identity, (uint8_t)h.rc});
            }
        }
        candidates += cand;
        accepted += acc;
    }, 64);
    st.candidatePairs = candidates;
    st.overlapsAccepted = accepted;
    {
        double si = 0, sl = 0;
        for (int t = 0; t < threads; t++) {
            si += sumIdentity[t];
            sl += sumLen[t];
        }
        if (accepted) {
            st.avgOverlapIdentity = si / (double)accepted;
            st.avgOverlapLength = sl / (double)accepted;
        }
    }
    std::vector<OverlapRec> ovs;
    {
        size_t tot = 0;
        for (auto& v : localOvs) tot += v.size();
        ovs.reserve(tot);
        for (auto& v : localOvs) {
            ovs.insert(ovs.end(), v.begin(), v.end());
            std::vector<OverlapRec>().swap(v);
        }
    }
    std::vector<uint8_t> contained(n);
    for (size_t i = 0; i < n; i++) contained[i] = containedA[i].load();
    containedA.reset();
    for (size_t i = 0; i < n; i++) st.readsContained += contained[i];
    st.tOverlap = stage.lap();

    // ---- 4. overlap graph
    std::vector<uint32_t> lens(n);
    for (size_t i = 0; i < n; i++) lens[i] = (uint32_t)U[i].seq.size();
    OverlapGraph g;
    g.build(ovs, lens, contained);
    std::vector<OverlapRec>().swap(ovs);
    st.edgesBefore = g.numEdges();
    g.reduceTransitive(p.fuzz);
    st.edgesAfter = g.edgesAfterReduction();
    g.selectBestOverlaps(p.ambiguity);
    st.links = g.numLinks();
    st.ambiguousJunctions = g.ambiguousJunctions();
    st.tGraph = stage.lap();

    // ---- 5. layout: follow the chosen links
    std::vector<std::string> contigSeqs;
    {
        std::vector<uint8_t> visited(n, 0);
        std::vector<uint32_t> stamp(n, 0);
        for (uint32_t r = 0; r < n; r++) {
            if (contained[r] || visited[r]) continue;
            uint32_t s = 2 * r;
            stamp[r] = r + 1;
            for (;;) {
                const int32_t pv = g.prev(s);
                if (pv < 0) break;
                const uint32_t pr = (uint32_t)pv >> 1;
                if (visited[pr] || stamp[pr] == r + 1) break;
                stamp[pr] = r + 1;
                s = (uint32_t)pv;
            }
            std::vector<uint32_t> path;
            std::vector<int32_t> offs;
            uint32_t cur = s;
            visited[cur >> 1] = 1;
            path.push_back(cur);
            for (;;) {
                const int32_t nx = g.next()[cur];
                if (nx < 0 || visited[(uint32_t)nx >> 1]) break;
                offs.push_back(g.nextOffset(cur));
                visited[(uint32_t)nx >> 1] = 1;
                path.push_back((uint32_t)nx);
                cur = (uint32_t)nx;
            }
            if ((int)path.size() < p.minContigReads) continue;
            std::string seq = orientedSeq(U, path[0]);
            for (size_t i = 1; i < path.size(); i++) {
                const std::string next = orientedSeq(U, path[i]);
                const int64_t prevLen = (int64_t)U[path[i - 1] >> 1].seq.size();
                const int64_t ov = prevLen - offs[i - 1];
                if (ov >= 0 && (size_t)ov < next.size()) seq.append(next, (size_t)ov, std::string::npos);
            }
            st.readsInLayout += path.size();
            contigSeqs.push_back(std::move(seq));
        }
    }
    st.tLayout = stage.lap();

    // ---- 6. consensus / error correction
    for (int round = 0; round < p.polishRounds && !contigSeqs.empty(); round++) {
        polishRound(contigSeqs, U, p);
        contigSeqs.erase(std::remove_if(contigSeqs.begin(), contigSeqs.end(),
                                        [&](const std::string& s) { return (int)s.size() < p.k + 1; }),
                         contigSeqs.end());
    }
    contigSeqs.erase(std::remove_if(contigSeqs.begin(), contigSeqs.end(),
                                    [&](const std::string& s) { return (int)s.size() < p.minContigLen; }),
                     contigSeqs.end());
    std::sort(contigSeqs.begin(), contigSeqs.end(),
              [](const std::string& a, const std::string& b) { return a.size() > b.size(); });
    st.tPolish = stage.lap();

    // ---- 7. orient to the reference, map reads once more, call variants
    std::unique_ptr<ReferenceIndex> refIndex;
    std::vector<int> orient(contigSeqs.size(), 1);
    if (ref && !ref->empty()) {
        refIndex.reset(new ReferenceIndex(*ref));
        for (size_t i = 0; i < contigSeqs.size(); i++) {
            orient[i] = refIndex->orientation(contigSeqs[i]);
            if (orient[i] < 0) contigSeqs[i] = revcomp(contigSeqs[i]);
        }
    }
    std::vector<Variant> pileupVars;
    std::vector<uint8_t> mapped;
    if (!contigSeqs.empty()) variantPass(contigSeqs, U, p, pileupVars, mapped);
    else mapped.assign(n, 0);
    for (size_t i = 0; i < n; i++)
        if (mapped[i]) st.readsIncorporated += weight[i];

    std::vector<size_t> lensOut;
    std::vector<ContigAlignment> aligns(contigSeqs.size());
    std::vector<std::pair<int64_t, int64_t>> covered;
    int64_t alignedEd = 0;
    if (refIndex) {
        st.hasReference = true;
        st.refLength = (long long)ref->size();
        for (size_t i = 0; i < contigSeqs.size(); i++) {
            if (orient[i] == 0) continue;
            aligns[i] = refIndex->align(contigSeqs[i]);
            if (!aligns[i].ok) continue;
            alignedEd += aligns[i].editDistance;
            covered.push_back({aligns[i].refStart, aligns[i].refEnd});
            for (auto v : aligns[i].variants) {
                v.contig = (int)i;
                res.variants.push_back(v);
            }
        }
        std::sort(covered.begin(), covered.end());
        int64_t cov = 0, curEnd = -1;
        for (const auto& iv : covered) {
            const int64_t s = std::max(iv.first, curEnd);
            if (iv.second > s) cov += iv.second - s;
            curEnd = std::max(curEnd, iv.second);
        }
        st.refCovered = cov;
        st.editDistance = alignedEd + (st.refLength - cov);
        st.identity = st.refLength ? 1.0 - (double)st.editDistance / (double)st.refLength : 0.0;
    }
    for (auto v : pileupVars) {
        if (refIndex && v.contig >= 0 && aligns[v.contig].ok) {
            const auto& cm = aligns[v.contig].cmap;
            int64_t c = v.cpos;
            int64_t r = (c >= 0 && c < (int64_t)cm.size()) ? cm[c] : -1;
            if (r < 0 && v.type == "INS" && c > 0 && cm[c - 1] >= 0) r = cm[c - 1] + 1;
            v.pos = r;
        }
        res.variants.push_back(v);
    }
    if (truth) {
        st.hasTruth = true;
        const EvalResult ev = evaluateVariants(res.variants, *truth, 5, ref);
        st.truthVariants = ev.truth;
        st.detectedVariants = ev.detected;
        st.tp = ev.tp;
        st.fp = ev.fp;
        st.fn = ev.fn;
    }

    for (size_t i = 0; i < contigSeqs.size(); i++) {
        Contig c;
        c.name = "contig_" + std::to_string(i + 1) + " len=" + std::to_string(contigSeqs[i].size());
        c.seq = std::move(contigSeqs[i]);
        lensOut.push_back(c.seq.size());
        st.reconstructionLength += c.seq.size();
        res.contigs.push_back(std::move(c));
    }
    st.contigs = res.contigs.size();
    st.largestContig = lensOut.empty() ? 0 : *std::max_element(lensOut.begin(), lensOut.end());
    st.n50 = computeN50(lensOut);
    st.tVariants = stage.lap();
    st.tTotal = total.elapsed();
    st.peakMemoryMB = (double)peakMemoryBytes() / (1024.0 * 1024.0);
    return res;
}

}  // namespace dna
