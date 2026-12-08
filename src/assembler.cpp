#include "assembler.h"

#include <algorithm>
#include <atomic>
#include <memory>
#include <unordered_map>

#include "agreement.h"
#include "graph.h"
#include "kmer_indeks.h"
#include "overlap.h"

using namespace std;

namespace dna {

namespace {

uint64_t hashSeq(const string& s) {
    uint64_t h = 1469598103934665603ULL;
    for (char c : s) h = (h ^ (uint8_t)c) * 1099511628211ULL;
    return mix64(h);
}

string orientedSeq(const vector<Read>& U, uint32_t node) {
    return (node & 1) ? revcomp(U[node >> 1].seq) : U[node >> 1].seq;
}

double overlapErrorLimit(const vector<Read>& U, const KmerIndex& index, const Params& p) {
    Params loose = p;
    loose.maxErr = max(p.maxErr, p.adaptErrLimit);
    vector<Hit> hits;
    vector<Minimizer> mz;
    vector<float> differences;
    const size_t step = max<size_t>(1, U.size() / 200);
    for (size_t i = 0; i < U.size(); i += step) {
        index.query(U[i].seq, -1, loose, hits, mz);
        for (const Hit& h : hits) {
            if (h.target == i) continue;
            const string other = h.rc ? revcomp(U[h.target].seq) : U[h.target].seq;
            const OvResult r = alignOverlap(U[i].seq, other, h.diag, loose);
            if (r.kind != OvKind::None) differences.push_back(1.0f - r.identity);
        }
    }
    if (differences.empty()) return p.maxErr;
    const auto middle = differences.begin() + differences.size() / 2;
    nth_element(differences.begin(), middle, differences.end());
    return max(p.maxErr, min(p.adaptErrLimit, 4.0 * *middle));
}

}

AssemblyResult assembleReads(vector<Read>& reads, const Params& p, const string* ref,
                             const vector<Variant>* truth) {
    AssemblyResult res;
    Stats& st = res.stats;
    Timer total, stage;
    st.readsTotal = reads.size();
    st.naivePairs = reads.size() * (reads.size() ? reads.size() - 1 : 0) / 2;

    vector<Read> U;
    vector<uint32_t> weight;
    {
        unordered_map<uint64_t, uint32_t> seen;
        seen.reserve(reads.size() * 2);
        U.reserve(reads.size());
        string rc;
        for (auto& r : reads) {
            if (r.seq.empty()) continue;
            revcompInto(r.seq, rc);
            const uint64_t h = min(hashSeq(r.seq), hashSeq(rc));
            auto it = seen.find(h);
            if (it != seen.end()) {
                weight[it->second]++;
                st.duplicatesRemoved++;
                continue;
            }
            seen.emplace(h, (uint32_t)U.size());
            U.push_back(move(r));
            weight.push_back(1);
        }
        reads.clear();
    }
    st.readsUnique = U.size();
    const size_t n = U.size();
    if (n == 0) return res;

    KmerIndex index;
    index.build(n, [&](size_t i) -> const string& { return U[i].seq; }, p);
    st.seeds = index.numSeeds();
    st.tIndex = stage.lap();

    Params overlapParams = p;
    if (p.adaptOcc)
        overlapParams.maxOcc = max(p.maxOcc, (int)(p.adaptOccFactor * index.typicalOccurrence()));
    st.repeatLimit = overlapParams.maxOcc;
    if (p.adaptErr) overlapParams.maxErr = overlapErrorLimit(U, index, overlapParams);
    st.overlapErrorLimit = overlapParams.maxErr;

    const int threads = resolveThreads(p.threads);
    vector<vector<OverlapRec>> localOvs(threads);
    unique_ptr<atomic<uint8_t>[]> containedA(new atomic<uint8_t>[n]());
    atomic<size_t> candidates{0}, accepted{0};
    vector<double> sumIdentity(threads, 0), sumLen(threads, 0);
    parallelFor(n, threads, [&](size_t b, size_t e, int tid) {
        vector<Hit> hits;
        vector<Minimizer> mz;
        string rc;
        size_t cand = 0, acc = 0;
        for (size_t i = b; i < e; i++) {
            const string& A = U[i].seq;
            index.query(A, (int64_t)i, overlapParams, hits, mz);
            for (const Hit& h : hits) {
                cand++;
                const string& B = U[h.target].seq;
                const string* Bp = &B;
                if (h.rc) {
                    revcompInto(B, rc);
                    Bp = &rc;
                }
                const OvResult r = alignOverlap(A, *Bp, h.diag, overlapParams);
                if (r.kind == OvKind::None) continue;
                acc++;
                sumIdentity[tid] += r.identity;
                sumLen[tid] += r.len;
                if (r.kind == OvKind::BContainedInA) containedA[h.target].store(1, memory_order_relaxed);
                else if (r.kind == OvKind::AContainedInB) containedA[i].store(1, memory_order_relaxed);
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
    vector<OverlapRec> ovs;
    {
        size_t tot = 0;
        for (auto& v : localOvs) tot += v.size();
        ovs.reserve(tot);
        for (auto& v : localOvs) {
            ovs.insert(ovs.end(), v.begin(), v.end());
            vector<OverlapRec>().swap(v);
        }
    }
    sort(ovs.begin(), ovs.end(), [](const OverlapRec& x, const OverlapRec& y) {
        return x.a != y.a ? x.a < y.a : x.b < y.b;
    });
    vector<uint8_t> contained(n);
    for (size_t i = 0; i < n; i++) contained[i] = containedA[i].load();
    containedA.reset();
    for (size_t i = 0; i < n; i++) st.readsContained += contained[i];
    st.tOverlap = stage.lap();

    vector<uint32_t> lens(n);
    for (size_t i = 0; i < n; i++) lens[i] = (uint32_t)U[i].seq.size();
    OverlapGraph g;
    g.build(ovs, lens, contained);
    vector<OverlapRec>().swap(ovs);
    st.edgesBefore = g.numEdges();
    g.reduceTransitive(p.fuzz);
    st.edgesAfter = g.edgesAfterReduction();
    g.selectBestOverlaps(p.ambiguity);
    st.links = g.numLinks();
    st.ambiguousJunctions = g.ambiguousJunctions();
    st.tGraph = stage.lap();

    vector<string> contigSeqs;
    {
        vector<uint8_t> visited(n, 0);
        vector<uint32_t> stamp(n, 0);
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
            vector<uint32_t> path;
            vector<int32_t> offs;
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
            string seq = orientedSeq(U, path[0]);
            for (size_t i = 1; i < path.size(); i++) {
                const string next = orientedSeq(U, path[i]);
                const int64_t prevLen = (int64_t)U[path[i - 1] >> 1].seq.size();
                const int64_t ov = prevLen - offs[i - 1];
                if (ov >= 0 && (size_t)ov < next.size()) seq.append(next, (size_t)ov, string::npos);
            }
            st.readsInLayout += path.size();
            contigSeqs.push_back(move(seq));
        }
    }
    st.tLayout = stage.lap();

    for (int round = 0; round < p.polishRounds && !contigSeqs.empty(); round++) {
        polishRound(contigSeqs, U, p);
        contigSeqs.erase(remove_if(contigSeqs.begin(), contigSeqs.end(),
                                        [&](const string& s) { return (int)s.size() < p.k + 1; }),
                         contigSeqs.end());
    }
    contigSeqs.erase(remove_if(contigSeqs.begin(), contigSeqs.end(),
                                    [&](const string& s) { return (int)s.size() < p.minContigLen; }),
                     contigSeqs.end());
    sort(contigSeqs.begin(), contigSeqs.end(),
              [](const string& a, const string& b) { return a.size() > b.size(); });
    st.tPolish = stage.lap();

    unique_ptr<ReferenceIndex> refIndex;
    vector<int> orient(contigSeqs.size(), 1);
    if (ref && !ref->empty()) {
        refIndex.reset(new ReferenceIndex(*ref));
        for (size_t i = 0; i < contigSeqs.size(); i++) {
            orient[i] = refIndex->orientation(contigSeqs[i]);
            if (orient[i] < 0) contigSeqs[i] = revcomp(contigSeqs[i]);
        }
    }
    vector<Variant> pileupVars;
    vector<uint8_t> mapped;
    if (!contigSeqs.empty()) variantPass(contigSeqs, U, p, pileupVars, mapped);
    else mapped.assign(n, 0);
    for (size_t i = 0; i < n; i++)
        if (mapped[i]) st.readsIncorporated += weight[i];

    vector<size_t> lensOut;
    vector<ContigAlignment> aligns(contigSeqs.size());
    vector<pair<int64_t, int64_t>> covered;
    int64_t alignedEd = 0;
    if (refIndex) {
        st.hasReference = true;
        st.refLength = (long long)ref->size();
        for (size_t i = 0; i < contigSeqs.size(); i++) {
            if (orient[i] == 0) continue;
            aligns[i] = refIndex->align(contigSeqs[i]);
            if (!aligns[i].ok) continue;
            alignedEd += aligns[i].editDistance;
            covered.insert(covered.end(), aligns[i].spans.begin(), aligns[i].spans.end());
            st.misjoins += aligns[i].misjoins;
            for (auto v : aligns[i].variants) {
                v.contig = (int)i;
                res.variants.push_back(v);
            }
        }
        sort(covered.begin(), covered.end());
        vector<pair<int64_t, int64_t>> merged;
        for (const auto& iv : covered) {
            if (!merged.empty() && iv.first <= merged.back().second)
                merged.back().second = max(merged.back().second, iv.second);
            else merged.push_back(iv);
        }
        int64_t cov = 0;
        for (const auto& iv : merged) cov += iv.second - iv.first;
        for (size_t i = 0; i < aligns.size(); i++) {
            for (const Jump& jump : aligns[i].jumps) {
                int64_t seen = 0;
                for (const auto& iv : merged)
                    seen += max<int64_t>(0, min(iv.second, jump.refTo) - max(iv.first, jump.refFrom));
                if (seen * 10 >= jump.refTo - jump.refFrom) continue;
                Variant v;
                v.type = "DEL";
                v.pos = jump.refFrom;
                v.cpos = jump.cpos;
                v.contig = (int)i;
                v.ref = ref->substr((size_t)jump.refFrom, (size_t)(jump.refTo - jump.refFrom));
                v.source = "reference";
                res.variants.push_back(v);
                st.misjoins--;
            }
        }
        st.refCovered = cov;
        st.editDistance = alignedEd + (st.refLength - cov);
        st.identity = st.refLength ? 1.0 - (double)st.editDistance / (double)st.refLength : 0.0;
    }
    for (auto v : pileupVars) {
        if (refIndex && v.contig >= 0 && aligns[v.contig].ok) aligns[v.contig].toReference(v);
        res.variants.push_back(v);
    }
    if (truth && ref) {
        st.hasTruth = true;
        const EvalResult ev = evaluateVariants(res.variants, *truth, *ref);
        st.truthVariants = ev.truth;
        st.detectedVariants = ev.detected;
        st.tp = ev.tp;
        st.fp = ev.fp;
        st.fn = ev.fn;
    }

    for (size_t i = 0; i < contigSeqs.size(); i++) {
        Contig c;
        c.name = "contig_" + to_string(i + 1) + " len=" + to_string(contigSeqs[i].size());
        c.seq = move(contigSeqs[i]);
        lensOut.push_back(c.seq.size());
        st.reconstructionLength += c.seq.size();
        res.contigs.push_back(move(c));
    }
    st.contigs = res.contigs.size();
    st.largestContig = lensOut.empty() ? 0 : *max_element(lensOut.begin(), lensOut.end());
    st.n50 = computeN50(lensOut);
    st.tVariants = stage.lap();
    st.tTotal = total.elapsed();
    st.peakMemoryMB = (double)peakMemoryBytes() / (1024.0 * 1024.0);
    return res;
}

}
