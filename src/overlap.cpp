#include "overlap.h"

#include <algorithm>
#include <vector>

namespace dna {

int bandedEditDistance(const char* a, int la, const char* b, int lb, int band, int maxEd) {
    if (std::abs(la - lb) > band) return maxEd + 1;
    const int INF = 1 << 28;
    const int width = 2 * band + 1;
    thread_local std::vector<int> prevRow, curRow;
    prevRow.assign(width + 2, INF);
    curRow.assign(width + 2, INF);
    // row i, column j stored at index j - (i - band)
    for (int j = 0; j <= std::min(lb, band); j++) prevRow[j + band] = j;
    for (int i = 1; i <= la; i++) {
        std::fill(curRow.begin(), curRow.end(), INF);
        const int jlo = std::max(0, i - band), jhi = std::min(lb, i + band);
        int rowMin = INF;
        for (int j = jlo; j <= jhi; j++) {
            const int k = j - (i - band);
            int best = INF;
            if (j == 0) {
                best = i;
            } else {
                // diagonal (i-1, j-1) -> prev index k ; up (i-1, j) -> k+1 ; left (i, j-1) -> k-1
                best = prevRow[k] + (a[i - 1] != b[j - 1]);
                if (k + 1 < width) best = std::min(best, prevRow[k + 1] + 1);
                if (k > 0) best = std::min(best, curRow[k - 1] + 1);
            }
            curRow[k] = best;
            rowMin = std::min(rowMin, best);
        }
        if (rowMin > maxEd) return maxEd + 1;
        std::swap(prevRow, curRow);
    }
    const int k = lb - la + band;
    if (k < 0 || k >= width) return maxEd + 1;
    int r = prevRow[k];
    return r > maxEd ? maxEd + 1 : r;
}

OvResult alignOverlap(const std::string& A, const std::string& Bp, int d, const Params& p) {
    OvResult res;
    const int la = (int)A.size(), lb = (int)Bp.size();
    const int aS = std::max(0, d), bS = std::max(0, -d);
    const int L = std::min(la - aS, lb - bS);
    if (L < p.minOverlap) return res;
    const int maxEd = (int)(p.maxErr * L);
    const int band = std::min(maxEd + 1, 32);
    const int ed = bandedEditDistance(A.data() + aS, L, Bp.data() + bS, L, band, maxEd);
    if (ed > maxEd) return res;
    res.len = L;
    res.ed = ed;
    res.identity = 1.0f - (float)ed / (float)L;
    if (d >= 0) res.kind = (d + lb <= la) ? OvKind::BContainedInA : OvKind::Dovetail;
    else res.kind = (d + lb >= la) ? OvKind::AContainedInB : OvKind::Dovetail;
    return res;
}

}  // namespace dna
