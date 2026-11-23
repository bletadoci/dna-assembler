// Approximate overlap detection (banded edit distance around a seed diagonal).
#pragma once

#include <cstdint>
#include <string>

#include "utils.h"

namespace dna {

// Edit distance between a[0,la) and b[0,lb) restricted to |i-j| <= band.
// Returns maxEd + 1 as soon as the distance is known to exceed maxEd.
int bandedEditDistance(const char* a, int la, const char* b, int lb, int band, int maxEd);

enum class OvKind { None, Dovetail, BContainedInA, AContainedInB };

struct OvResult {
    OvKind kind = OvKind::None;
    int len = 0;           // aligned overlap length
    int ed = 0;            // edit distance inside the overlap
    float identity = 0.f;  // 1 - ed/len
};

// A and Bp (B already oriented to match A) overlap with Bp starting at offset d in A.
OvResult alignOverlap(const std::string& A, const std::string& Bp, int d, const Params& p);

// Stored for every accepted (non-contained) dovetail overlap.
struct OverlapRec {
    uint32_t a, b;
    int32_t d;       // start of b (oriented by rc) relative to a; may be negative
    float identity;
    uint8_t rc;
};

}  // namespace dna
