#include "overlap.h"

#include <algorithm>
#include <vector>

using namespace std;

namespace dna {

int bandedEditDistance(const char* a, int la, const char* b, int lb, int band, int maxEd) {
    if (abs(la - lb) > band) return maxEd + 1;
    const int INF = 1 << 28;
    const int width = 2 * band + 1;
    thread_local vector<int> prevRow, curRow;
    prevRow.assign(width + 2, INF);
    curRow.assign(width + 2, INF);
    for (int j = 0; j <= min(lb, band); j++) prevRow[j + band] = j;
    for (int i = 1; i <= la; i++) {
        fill(curRow.begin(), curRow.end(), INF);
        const int jlo = max(0, i - band), jhi = min(lb, i + band);
        int rowMin = INF;
        for (int j = jlo; j <= jhi; j++) {
            const int k = j - (i - band);
            int best = INF;
            if (j == 0) {
                best = i;
            } else {
                best = prevRow[k] + (a[i - 1] != b[j - 1]);
                if (k + 1 < width) best = min(best, prevRow[k + 1] + 1);
                if (k > 0) best = min(best, curRow[k - 1] + 1);
            }
            curRow[k] = best;
            rowMin = min(rowMin, best);
        }
        if (rowMin > maxEd) return maxEd + 1;
        swap(prevRow, curRow);
    }
    const int k = lb - la + band;
    if (k < 0 || k >= width) return maxEd + 1;
    int r = prevRow[k];
    return r > maxEd ? maxEd + 1 : r;
}

OvResult alignOverlap(const string& A, const string& Bp, int d, const Params& p) {
    OvResult res;
    const int la = (int)A.size(), lb = (int)Bp.size();
    const int aS = max(0, d), bS = max(0, -d);
    const int L = min(la - aS, lb - bS);
    if (L < p.minOverlap) return res;
    const int maxEd = (int)(p.maxErr * L);
    const int band = min(maxEd + 1, 32);
    const int ed = bandedEditDistance(A.data() + aS, L, Bp.data() + bS, L, band, maxEd);
    if (ed > maxEd) return res;
    res.len = L;
    res.ed = ed;
    res.identity = 1.0f - (float)ed / (float)L;
    if (d >= 0 && d + lb <= la) res.kind = OvKind::BContainedInA;
    else if (d <= 0 && d + lb >= la) res.kind = OvKind::AContainedInB;
    else res.kind = OvKind::Dovetail;
    return res;
}

}
