// Minimal assert-style tests (no framework needed).
#include <iostream>

#include "agreement.h"
#include "assembler.h"
#include "kmer_indeks.h"
#include "overlap.h"
#include "simulator.h"

using namespace dna;

static int failures = 0;
#define CHECK(cond)                                                                  \
    do {                                                                             \
        if (!(cond)) {                                                               \
            std::cerr << "FAIL " << __FILE__ << ":" << __LINE__ << "  " #cond "\n"; \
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
    CHECK(bandedEditDistance("AAAAAAAA", 8, "TTTTTTTT", 8, 3, 2) == 3);  // exceeds maxEd -> maxEd+1
}

static void testMinimizersStrandSymmetric() {
    Rng rng(7);
    std::string s;
    for (int i = 0; i < 300; i++) s += baseChar((int)rng.below(4));
    std::vector<Minimizer> a, b;
    computeMinimizers(s, 16, 6, a);
    computeMinimizers(revcomp(s), 16, 6, b);
    std::vector<uint64_t> ha, hb;
    for (auto& m : a) ha.push_back(m.h);
    for (auto& m : b) hb.push_back(m.h);
    std::sort(ha.begin(), ha.end());
    std::sort(hb.begin(), hb.end());
    CHECK(!ha.empty());
    CHECK(ha == hb);
}

static void testOverlap() {
    Rng rng(3);
    std::string g;
    for (int i = 0; i < 400; i++) g += baseChar((int)rng.below(4));
    Params p;
    std::string A = g.substr(0, 200), B = g.substr(120, 200);
    OvResult r = alignOverlap(A, B, 120, p);
    CHECK(r.kind == OvKind::Dovetail && r.ed == 0 && r.len == 80);
    std::string C = g.substr(50, 100);
    r = alignOverlap(A, C, 50, p);
    CHECK(r.kind == OvKind::BContainedInA);
    std::string noisy = B;
    noisy[10] = noisy[10] == 'A' ? 'C' : 'A';
    r = alignOverlap(A, noisy, 120, p);
    CHECK(r.kind == OvKind::Dovetail && r.ed == 1);
    std::string other;
    for (int i = 0; i < 200; i++) other += baseChar((int)rng.below(4));
    CHECK(alignOverlap(A, other, 120, p).kind == OvKind::None);
}

static void testIndexFindsOverlap() {
    Rng rng(11);
    std::string g;
    for (int i = 0; i < 1000; i++) g += baseChar((int)rng.below(4));
    std::vector<std::string> seqs = {g.substr(0, 300), revcomp(g.substr(200, 300)), g.substr(700, 250)};
    Params p;
    KmerIndex idx;
    idx.build(seqs.size(), [&](size_t i) -> const std::string& { return seqs[i]; }, p);
    std::vector<Hit> hits;
    std::vector<Minimizer> mz;
    idx.query(seqs[0], 0, p, hits, mz);
    CHECK(hits.size() == 1);  // read 1 overlaps (reverse strand); read 2 does not
    if (!hits.empty()) {
        CHECK(hits[0].target == 1 && hits[0].rc);
        CHECK(std::abs(hits[0].diag - 200) <= 2);
    }
}

static void testAlignToContig() {
    std::string C = "ACGTACGGATCCTAGGCTAACGTTAGCATCG";
    std::string q = C.substr(5, 15);
    q.erase(7, 1);  // deletion in read
    std::vector<char> ops;
    int start, cost;
    CHECK(alignToContig(q, C, 5, 6, 5, ops, start, cost));
    CHECK(start == 5 && cost == 1);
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
    std::cout << "end-to-end: " << n << " reads, contigs=" << r.stats.contigs << " len=" << r.stats.reconstructionLength
              << " identity=" << r.stats.identity << " incorporated=" << r.stats.readsIncorporated
              << " TP=" << r.stats.tp << " FP=" << r.stats.fp << " FN=" << r.stats.fn << "\n";
    CHECK(r.stats.contigs >= 1);
    CHECK(r.stats.identity > 0.98);
    CHECK(r.stats.readsIncorporated > n * 9 / 10);
    CHECK(r.stats.tp * 10 >= r.stats.truthVariants * 7);  // >= 70% of planted variants
    CHECK(r.stats.candidatePairs < r.stats.naivePairs / 20);
}

int main() {
    testRevcomp();
    testEditDistance();
    testMinimizersStrandSymmetric();
    testOverlap();
    testIndexFindsOverlap();
    testAlignToContig();
    testEndToEnd();
    if (failures) {
        std::cerr << failures << " check(s) failed\n";
        return 1;
    }
    std::cout << "all tests passed\n";
    return 0;
}
