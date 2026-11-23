#include "simulator.h"

#include <algorithm>

namespace dna {

namespace {

char otherBase(Rng& rng, char b) {
    for (;;) {
        char c = baseChar((int)rng.below(4));
        if (c != b) return c;
    }
}

char phred(int q) { return (char)(33 + std::max(2, std::min(41, q))); }

}  // namespace

SimData simulate(const SimParams& p) {
    Rng rng(p.seed);
    SimData d;
    const size_t G = p.genomeLen;

    // --- reference with planted repeats
    d.ref.resize(G);
    for (size_t i = 0; i < G; i++) d.ref[i] = baseChar((int)rng.below(4));
    if ((size_t)p.repeatLen * 4 < G) {
        for (int r = 0; r < p.repeats; r++) {
            size_t src = rng.below(G - p.repeatLen), dst = rng.below(G - p.repeatLen);
            for (int i = 0; i < p.repeatLen; i++) d.ref[dst + i] = d.ref[src + i];
        }
    }

    // --- variant sites (spaced out so each one is independently checkable)
    struct Site {
        size_t pos;
        bool het;
    };
    std::vector<Site> sites;
    auto pickSites = [&](double rate, bool het) {
        size_t n = (size_t)(rate * G);
        for (size_t i = 0; i < n; i++) sites.push_back({200 + rng.below(G > 450 ? G - 450 : 1), het});
    };
    pickSites(p.mutRate, false);
    if (p.hetFrac > 0) pickSites(p.hetMutRate, true);
    std::sort(sites.begin(), sites.end(), [](const Site& a, const Site& b) { return a.pos < b.pos; });
    std::vector<Site> kept;
    for (const auto& s : sites)
        if (kept.empty() || s.pos >= kept.back().pos + 60) kept.push_back(s);

    std::string S, S2;  // sample haplotype, subpopulation haplotype
    S.reserve(G + 100);
    S2.reserve(G + 100);
    size_t cur = 0;
    for (const auto& s : kept) {
        S.append(d.ref, cur, s.pos - cur);
        S2.append(d.ref, cur, s.pos - cur);
        Variant v;
        v.pos = (int64_t)s.pos;
        v.freq = s.het ? p.hetFrac : 1.0;
        v.source = "truth";
        double t = rng.uniform();
        std::string text;  // what the variant haplotype has instead of the reference span
        size_t consumed = 1;
        if (t < 0.70) {
            v.type = "SNP";
            v.ref = std::string(1, d.ref[s.pos]);
            v.alt = std::string(1, otherBase(rng, d.ref[s.pos]));
            text = v.alt;
        } else if (t < 0.85) {
            v.type = "INS";
            size_t len = 1 + rng.below(3);
            for (size_t i = 0; i < len; i++) v.alt += baseChar((int)rng.below(4));
            text = v.alt + std::string(1, d.ref[s.pos]);
        } else {
            v.type = "DEL";
            size_t len = 1 + rng.below(3);
            v.ref = d.ref.substr(s.pos, len);
            consumed = len;
        }
        S2 += text;
        if (s.het) S.append(d.ref, s.pos, consumed);  // fixed haplotype keeps the reference here
        else S += text;
        cur = s.pos + consumed;
        d.truth.push_back(v);
    }
    S.append(d.ref, cur, G - cur);
    S2.append(d.ref, cur, G - cur);
    // --- coverage profile (uneven coverage across 2 kb blocks)
    const size_t blockSize = 2000;
    size_t nBlocks = std::max<size_t>(1, G / blockSize);
    std::vector<double> cdf(nBlocks);
    double acc = 0;
    for (size_t b = 0; b < nBlocks; b++) {
        acc += p.uneven ? 0.4 + 1.2 * rng.uniform() : 1.0;
        cdf[b] = acc;
    }

    size_t nReads = p.numReads;
    if (nReads == 0) nReads = (size_t)(p.coverage * (double)G / p.readLenMean);

    d.reads.reserve(nReads);
    std::string seq, qual;
    while (d.reads.size() < nReads) {
        const bool het = p.hetFrac > 0 && rng.uniform() < p.hetFrac;
        const std::string& hap = het ? S2 : S;
        const size_t H = hap.size();
        int L = (int)std::lround(p.readLenMean + p.readLenSd * rng.normal());
        L = std::max(p.readLenMin, std::min<int>(L, (int)H));
        double u = rng.uniform() * acc;
        size_t b = (size_t)(std::lower_bound(cdf.begin(), cdf.end(), u) - cdf.begin());
        if (b >= nBlocks) b = nBlocks - 1;
        double frac = ((double)b + rng.uniform()) / (double)nBlocks;
        size_t start = (size_t)(frac * (double)H);
        if (start + L > H) start = H - L;

        seq.clear();
        qual.clear();
        for (int i = 0; i < L; i++) {
            char c = hap[start + i];
            double r = rng.uniform();
            if (r < p.delRate) continue;
            if (r < p.delRate + p.insRate) {
                seq += baseChar((int)rng.below(4));
                qual += phred(rng.uniform() < 0.7 ? 8 + (int)rng.below(10) : 25 + (int)rng.below(10));
            } else if (r < p.delRate + p.insRate + p.subRate) {
                seq += otherBase(rng, c);
                qual += phred(rng.uniform() < 0.7 ? 8 + (int)rng.below(10) : 25 + (int)rng.below(10));
                continue;
            }
            seq += c;
            qual += phred((int)std::lround(34 + 3 * rng.normal()));
        }
        if (seq.size() < 30) continue;
        Read r;
        r.name = "r" + std::to_string(d.reads.size());
        if (rng.uniform() < 0.5) {
            r.seq = revcomp(seq);
            r.qual.assign(qual.rbegin(), qual.rend());
        } else {
            r.seq = seq;
            r.qual = qual;
        }
        if (!p.qualities) r.qual.clear();
        d.reads.push_back(r);
        if (rng.uniform() < p.dupRate && d.reads.size() < nReads) {
            Read dup = d.reads.back();
            dup.name = "r" + std::to_string(d.reads.size());
            if (rng.uniform() < 0.5) {
                dup.seq = revcomp(dup.seq);
                dup.qual.assign(dup.qual.rbegin(), dup.qual.rend());
            }
            d.reads.push_back(dup);
        }
    }
    return d;
}

bool writeSimData(const std::string& prefix, const SimData& d, bool qualities) {
    bool ok = true;
    if (qualities) ok &= writeFastq(prefix + ".reads.fq", d.reads);
    else ok &= writeFasta(prefix + ".reads.fa", d.reads);
    std::vector<Read> ref(1);
    ref[0].name = "reference";
    ref[0].seq = d.ref;
    ok &= writeFasta(prefix + ".ref.fa", ref);
    ok &= writeTruth(prefix + ".truth.tsv", d.truth);
    return ok;
}

}  // namespace dna
