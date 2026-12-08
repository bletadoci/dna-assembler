#include <cstdio>
#include <iostream>

#include "agreement.h"
#include "assembler.h"
#include "kmer_indeks.h"
#include "overlap.h"
#include "simulator.h"

using namespace std;

using namespace dna;

static int failures = 0;
#define CHECK(cond)                                                                  \
    do {                                                                             \
        if (!(cond)) {                                                               \
            cerr << "FAIL " << __FILE__ << ":" << __LINE__ << "  " #cond "\n"; \
            failures++;                                                              \
        }                                                                            \
    } while (0)

static void testRevcomp() {
    CHECK(revcomp("ACGTT") == "AACGT");
    CHECK(revcomp(revcomp("GATTACA")) == "GATTACA");
}

static void testEditDistance() {
    CHECK(bandedEditDistance("ACGT", 4, "ACGT", 4, 3, 5) == 0);
    CHECK(bandedEditDistance("ACGT", 4, "AGGT", 4, 3, 5) == 1);
    CHECK(bandedEditDistance("ACGTA", 5, "ACTA", 4, 3, 5) == 1);
    CHECK(bandedEditDistance("AAAAAAAA", 8, "TTTTTTTT", 8, 3, 2) == 3);
}

static void testMinimizersStrandSymmetric() {
    Rng rng(7);
    string s;
    for (int i = 0; i < 300; i++) s += baseChar((int)rng.below(4));
    vector<Minimizer> a, b;
    computeMinimizers(s, 16, 6, a);
    computeMinimizers(revcomp(s), 16, 6, b);
    vector<uint64_t> ha, hb;
    for (auto& m : a) ha.push_back(m.h);
    for (auto& m : b) hb.push_back(m.h);
    sort(ha.begin(), ha.end());
    sort(hb.begin(), hb.end());
    CHECK(!ha.empty());
    CHECK(ha == hb);
}

static void testOverlap() {
    Rng rng(3);
    string g;
    for (int i = 0; i < 400; i++) g += baseChar((int)rng.below(4));
    Params p;
    string A = g.substr(0, 200), B = g.substr(120, 200);
    OvResult r = alignOverlap(A, B, 120, p);
    CHECK(r.kind == OvKind::Dovetail && r.ed == 0 && r.len == 80);
    string C = g.substr(50, 100);
    r = alignOverlap(A, C, 50, p);
    CHECK(r.kind == OvKind::BContainedInA);
    string noisy = B;
    noisy[10] = noisy[10] == 'A' ? 'C' : 'A';
    r = alignOverlap(A, noisy, 120, p);
    CHECK(r.kind == OvKind::Dovetail && r.ed == 1);
    string other;
    for (int i = 0; i < 200; i++) other += baseChar((int)rng.below(4));
    CHECK(alignOverlap(A, other, 120, p).kind == OvKind::None);
}

static void testIndexFindsOverlap() {
    Rng rng(11);
    string g;
    for (int i = 0; i < 1000; i++) g += baseChar((int)rng.below(4));
    vector<string> seqs = {g.substr(0, 300), revcomp(g.substr(200, 300)), g.substr(700, 250)};
    Params p;
    KmerIndex idx;
    idx.build(seqs.size(), [&](size_t i) -> const string& { return seqs[i]; }, p);
    vector<Hit> hits;
    vector<Minimizer> mz;
    idx.query(seqs[0], 0, p, hits, mz);
    CHECK(hits.size() == 1);
    if (!hits.empty()) {
        CHECK(hits[0].target == 1 && hits[0].rc);
        CHECK(abs(hits[0].diag - 200) <= 2);
    }
}

static void testAlignToContig() {
    string C = "ACGTACGGATCCTAGGCTAACGTTAGCATCG";
    string q = C.substr(5, 15);
    q.erase(7, 1);
    vector<char> ops;
    int start, cost;
    CHECK(alignToContig(q, C, 5, 6, 5, ops, start, cost));
    CHECK(start == 5 && cost == 1);
}

static void testReportedIndelsRebuildContig() {
    Rng rng(21);
    int wrong = 0;
    for (int trial = 0; trial < 2000; trial++) {
        string ref;
        for (int i = 0; i < 200; i++) ref += baseChar((int)rng.below(4));
        string contig = ref;
        const size_t pos = 80 + rng.below(40), len = 1 + rng.below(4);
        string ins;
        for (size_t i = 0; i < len; i++) ins += baseChar((int)rng.below(4));
        const int shape = trial % 4;
        if (shape == 0) {
            contig.insert(pos, ins);
        } else if (shape == 1) {
            contig.erase(pos, len);
        } else if (shape == 2) {
            contig.insert(pos + 1 + rng.below(2), "G");
            contig.insert(pos, ins);
        } else {
            contig.erase(pos + len + 1 + rng.below(2), 1);
            contig.erase(pos, len);
        }
        const ContigAlignment a = ReferenceIndex(ref).align(contig);
        string rebuilt = ref;
        for (auto v = a.variants.rbegin(); v != a.variants.rend(); ++v)
            rebuilt.replace((size_t)v->pos, v->ref.size(), v->alt);
        wrong += rebuilt != contig;
    }
    if (wrong) cerr << wrong << " of 2000 variant reports do not rebuild the contig\n";
    CHECK(wrong == 0);
}

static void testGraderComparesIndelContent() {
    const string ref = "ACGTTACGGA";
    auto ins = [](int64_t pos, const string& alt) {
        Variant v;
        v.type = "INS";
        v.pos = pos;
        v.alt = alt;
        return v;
    };
    const vector<Variant> truth = {ins(4, "CTC")};
    CHECK(evaluateVariants({ins(4, "CTC")}, truth, ref).tp == 1);
    CHECK(evaluateVariants({ins(3, "TCC")}, truth, ref).tp == 0);
    CHECK(evaluateVariants({ins(5, "CAT")}, {ins(4, "TCA")}, ref).tp == 1);
}

static string randomDna(Rng& rng, int n) {
    string s;
    for (int i = 0; i < n; i++) s += baseChar((int)rng.below(4));
    return s;
}

static void testIndelsNearContigEnds() {
    Rng rng(31);
    int wrong = 0;
    for (int trial = 0; trial < 2000; trial++) {
        const string ref = randomDna(rng, 200);
        string contig = ref;
        const size_t len = 1 + rng.below(3), off = 6 + rng.below(12);
        const size_t pos = trial % 2 ? off : ref.size() - off - len;
        if (trial % 4 < 2) contig.insert(pos, randomDna(rng, (int)len));
        else contig.erase(pos, len);
        const ContigAlignment a = ReferenceIndex(ref).align(contig);
        string rebuilt = ref;
        size_t edits = 0;
        for (auto v = a.variants.rbegin(); v != a.variants.rend(); ++v) {
            rebuilt.replace((size_t)v->pos, v->ref.size(), v->alt);
            edits += max(v->ref.size(), v->alt.size());
        }
        wrong += edits > len || rebuilt.find(contig.substr(len, contig.size() - 2 * len)) == string::npos;
    }
    if (wrong) cerr << wrong << " of 2000 indels near a contig end are misreported\n";
    CHECK(wrong == 0);
}

static void testReadOverhangIsNotAnInsertion() {
    Rng rng(41);
    const string genome = randomDna(rng, 400);
    const vector<string> contigs = {genome.substr(50, 300)};
    vector<Read> reads(20, Read{"right", genome.substr(230, 128), ""});
    reads.insert(reads.end(), 20, Read{"left", genome.substr(42, 128), ""});
    vector<Variant> variants;
    vector<uint8_t> mapped;
    CHECK(variantPass(contigs, reads, Params(), variants, mapped) == reads.size());
    CHECK(variants.empty());
}

static void testDeletionBesideSnpStaysWhole() {
    Rng rng(43);
    const string genome = randomDna(rng, 300);
    const string whole = genome.substr(60, 150);
    string deleted = whole, changed = whole;
    deleted.erase(70, 2);
    changed[71] = changed[71] == 'A' ? 'C' : 'A';
    vector<Read> reads(20, Read{"r", whole, ""});
    reads.insert(reads.end(), 10, Read{"d", deleted, ""});
    reads.insert(reads.end(), 10, Read{"s", changed, ""});
    vector<Variant> variants;
    vector<uint8_t> mapped;
    variantPass({genome}, reads, Params(), variants, mapped);
    size_t deletions = 0, longest = 0;
    for (const auto& v : variants)
        if (v.type == "DEL") {
            deletions++;
            longest = max(longest, v.ref.size());
        }
    CHECK(deletions == 1 && longest == 2);
}

static void testContainedAtOffsetZero() {
    Rng rng(47);
    const string genome = randomDna(rng, 200);
    CHECK(alignOverlap(genome.substr(0, 100), genome.substr(0, 150), 0, Params()).kind == OvKind::AContainedInB);
}

static bool loadText(const string& text, vector<Read>& reads) {
    const char* path = "dnatests_input.tmp";
    {
        ofstream o(path, ios::binary);
        o << text;
    }
    reads.clear();
    string err;
    const bool ok = loadReads(path, reads, err);
    remove(path);
    return ok;
}

static void testLoadReads() {
    vector<Read> r;
    CHECK(loadText("\xEF\xBB\xBF>x\nACGT\nACGT\n", r) && r.size() == 1 && r[0].seq == "ACGTACGT");
    CHECK(loadText(">x\r\nACGT \r\nACGT\t\r\n", r) && r.size() == 1 && r[0].seq == "ACGTACGT");
    CHECK(loadText("@a\nACGT\n+\nIIII\n", r) && r.size() == 1);
    CHECK(!loadText("@a\nACGT\n+\nIIII\n@b\nACGT\n", r));
    CHECK(!loadText("@a\nACGT\nIIII\nIIII\n", r));
}

static void testWrongJoinIsNotReportedAsAVariant() {
    Rng rng(53);
    const string ref = randomDna(rng, 20000);
    const ReferenceIndex index(ref);
    for (const bool flipped : {false, true}) {
        const string distant = ref.substr(2000, 1500);
        const string contig = ref.substr(12000, 1500) + (flipped ? revcomp(distant) : distant);
        const ContigAlignment a = index.align(contig);
        CHECK(a.ok && a.misjoins == 1);
        CHECK(a.variants.empty() && a.editDistance <= 2);
        Variant v;
        v.type = "SNP";
        v.cpos = 2000;
        v.ref = string(1, contig[2000]);
        a.toReference(v);
        CHECK(v.pos >= 0 && v.ref == string(1, ref[v.pos]));
    }
    string longGap = ref.substr(4000, 3000);
    longGap.erase(1500, 40);
    const ContigAlignment a = index.align(longGap);
    CHECK(a.misjoins == 0 && a.editDistance == 40);
}

static void testSameResultForAnyThreadCount() {
    SimParams sp;
    sp.genomeLen = 20000;
    sp.subRate = 0.03;
    sp.seed = 3;
    const SimData d = simulate(sp);
    vector<string> results;
    for (const int threads : {1, 4, 4}) {
        Params p;
        p.threads = threads;
        vector<Read> reads = d.reads;
        string all;
        for (const auto& c : assembleReads(reads, p).contigs) all += c.seq + "\n";
        results.push_back(all);
    }
    CHECK(results[0] == results[1] && results[1] == results[2]);
}

static void testLargeDeletionIsReportedAsAMutation() {
    Rng rng(59);
    const string ref = randomDna(rng, 12000);
    const string sample = ref.substr(0, 5000) + ref.substr(8000);
    vector<Read> reads;
    for (size_t at = 0; at + 150 <= sample.size(); at += 5) reads.push_back({"r", sample.substr(at, 150), ""});
    const AssemblyResult r = assembleReads(reads, Params(), &ref);
    CHECK(r.stats.misjoins == 0);
    size_t longest = 0;
    for (const auto& v : r.variants)
        if (v.type == "DEL") longest = max(longest, v.ref.size());
    CHECK(longest >= 2990 && longest <= 3010);
}

static void testInvertedRepeatIsNotAWrongJoin() {
    Rng rng(61);
    const string repeat = randomDna(rng, 300);
    const string head = randomDna(rng, 1000) + repeat + randomDna(rng, 1000);
    const string ref = head + revcomp(repeat) + randomDna(rng, 1000);
    const ContigAlignment a = ReferenceIndex(ref).align(head);
    CHECK(a.ok && a.misjoins == 0);
    CHECK(a.variants.empty() && a.editDistance == 0);
}

static void testHighCoverageStaysWhole() {
    SimParams sp;
    sp.genomeLen = 5000;
    sp.coverage = 300;
    sp.seed = 9;
    SimData d = simulate(sp);
    const AssemblyResult r = assembleReads(d.reads, Params(), &d.ref, &d.truth);
    CHECK(r.stats.repeatLimit > Params().maxOcc);
    CHECK(r.stats.contigs == 1);
    CHECK(r.stats.identity > 0.99);
    CHECK(r.stats.fp <= 2);
}

static void testEndToEnd() {
    SimParams sp;
    sp.genomeLen = 30000;
    sp.coverage = 30;
    sp.seed = 5;
    SimData d = simulate(sp);
    Params p;
    p.threads = 2;
    size_t n = d.reads.size();
    AssemblyResult r = assembleReads(d.reads, p, &d.ref, &d.truth);
    cout << "end-to-end: " << n << " reads, contigs=" << r.stats.contigs << " len=" << r.stats.reconstructionLength
              << " identity=" << r.stats.identity << " incorporated=" << r.stats.readsIncorporated
              << " TP=" << r.stats.tp << " FP=" << r.stats.fp << " FN=" << r.stats.fn << "\n";
    CHECK(r.stats.contigs >= 1);
    CHECK(r.stats.identity > 0.98);
    CHECK(r.stats.readsIncorporated > n * 9 / 10);
    CHECK(r.stats.tp * 10 >= r.stats.truthVariants * 7);
    CHECK(r.stats.candidatePairs < r.stats.naivePairs / 20);
}

int main() {
    testRevcomp();
    testEditDistance();
    testMinimizersStrandSymmetric();
    testOverlap();
    testIndexFindsOverlap();
    testAlignToContig();
    testReportedIndelsRebuildContig();
    testGraderComparesIndelContent();
    testIndelsNearContigEnds();
    testReadOverhangIsNotAnInsertion();
    testDeletionBesideSnpStaysWhole();
    testContainedAtOffsetZero();
    testLoadReads();
    testWrongJoinIsNotReportedAsAVariant();
    testSameResultForAnyThreadCount();
    testLargeDeletionIsReportedAsAMutation();
    testInvertedRepeatIsNotAWrongJoin();
    testHighCoverageStaysWhole();
    testEndToEnd();
    if (failures) {
        cerr << failures << " check(s) failed\n";
        return 1;
    }
    cout << "all tests passed\n";
    return 0;
}
