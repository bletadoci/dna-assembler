#include "stats.h"

#include <algorithm>
#include <iomanip>
#include <ostream>
#include <sstream>

using namespace std;

namespace dna {

size_t computeN50(vector<size_t> lens) {
    sort(lens.begin(), lens.end(), greater<size_t>());
    size_t total = 0;
    for (size_t l : lens) total += l;
    size_t acc = 0;
    for (size_t l : lens) {
        acc += l;
        if (acc * 2 >= total) return l;
    }
    return 0;
}

static double pct(size_t a, size_t b) { return b ? 100.0 * (double)a / (double)b : 0.0; }

void printStats(ostream& os, const Stats& s) {
    os << fixed << setprecision(3);
    os << "=== Reads ===\n";
    os << "reads total:               " << s.readsTotal << "\n";
    os << "duplicates removed:        " << s.duplicatesRemoved << "\n";
    os << "contained reads:           " << s.readsContained << "\n";
    os << "reads placed in layout:    " << s.readsInLayout << "\n";
    os << "reads incorporated:        " << s.readsIncorporated << " (" << setprecision(2)
       << pct(s.readsIncorporated, s.readsTotal) << "%)\n"
       << setprecision(3);
    os << "=== Overlaps ===\n";
    os << "indexed seeds:             " << s.seeds << "\n";
    os << "candidate comparisons:     " << s.candidatePairs << " (naive all-pairs: " << s.naivePairs << ", "
       << setprecision(4) << pct(s.candidatePairs, s.naivePairs) << "%)\n"
       << setprecision(3);
    os << "k-mer repeat limit:        " << s.repeatLimit << "\n";
    os << "allowed overlap error:     " << s.overlapErrorLimit << "\n";
    os << "overlaps identified:       " << s.overlapsAccepted << "\n";
    os << "avg overlap identity:      " << s.avgOverlapIdentity << "\n";
    os << "avg overlap length:        " << s.avgOverlapLength << "\n";
    os << "=== Graph ===\n";
    os << "edges (before/after TR):   " << s.edgesBefore << " / " << s.edgesAfter << "\n";
    os << "links chosen:              " << s.links << "\n";
    os << "ambiguous junctions:       " << s.ambiguousJunctions << "\n";
    os << "=== Reconstruction ===\n";
    os << "contigs:                   " << s.contigs << "\n";
    os << "reconstruction length:     " << s.reconstructionLength << "\n";
    os << "largest contig / N50:      " << s.largestContig << " / " << s.n50 << "\n";
    if (s.hasReference) {
        os << "=== Against reference ===\n";
        os << "reference length:          " << s.refLength << "\n";
        os << "reference covered:         " << s.refCovered << " (" << setprecision(2)
           << pct((size_t)s.refCovered, (size_t)s.refLength) << "%)\n"
           << setprecision(3);
        os << "wrong joins:               " << s.misjoins << "\n";
        os << "edit distance:             " << s.editDistance << "\n";
        os << "accuracy (identity):       " << setprecision(4) << 100.0 * s.identity << "%\n"
           << setprecision(3);
    }
    if (s.hasTruth) {
        os << "=== Variants ===\n";
        os << "planted variants:          " << s.truthVariants << "\n";
        os << "reported variants:         " << s.detectedVariants << "\n";
        os << "correctly detected (TP):   " << s.tp << "\n";
        os << "false positives:           " << s.fp << "\n";
        os << "missed (FN):               " << s.fn << "\n";
    }
    os << "=== Performance ===\n";
    os << "time index:                " << s.tIndex << " s\n";
    os << "time overlaps:             " << s.tOverlap << " s\n";
    os << "time graph:                " << s.tGraph << " s\n";
    os << "time layout:               " << s.tLayout << " s\n";
    os << "time polish:               " << s.tPolish << " s\n";
    os << "time variants:             " << s.tVariants << " s\n";
    os << "execution time (total):    " << s.tTotal << " s\n";
    os << "peak memory:               " << s.peakMemoryMB << " MB\n";
}

string statsCsvHeader() {
    return "reads,unique,candidate_pairs,naive_pairs,overlaps,avg_overlap_identity,contigs,length,n50,"
           "incorporated_pct,identity_pct,edit_distance,tp,fp,fn,wrong_joins,t_index,t_overlap,t_graph,t_layout,"
           "t_polish,t_variants,t_total,peak_mb";
}

string statsCsvRow(const Stats& s) {
    ostringstream o;
    o << fixed << setprecision(4);
    o << s.readsTotal << ',' << s.readsUnique << ',' << s.candidatePairs << ',' << s.naivePairs << ','
      << s.overlapsAccepted << ',' << s.avgOverlapIdentity << ',' << s.contigs << ','
      << s.reconstructionLength << ',' << s.n50 << ',' << pct(s.readsIncorporated, s.readsTotal) << ','
      << 100.0 * s.identity << ',' << s.editDistance << ',' << s.tp << ',' << s.fp << ',' << s.fn << ',' << s.misjoins << ','
      << s.tIndex << ',' << s.tOverlap << ',' << s.tGraph << ',' << s.tLayout << ',' << s.tPolish << ','
      << s.tVariants << ',' << s.tTotal << ',' << s.peakMemoryMB;
    return o.str();
}

}
