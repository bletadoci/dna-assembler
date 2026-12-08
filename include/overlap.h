#pragma once

#include <cstdint>
#include <string>

#include "utils.h"

namespace dna {

using namespace std;

int bandedEditDistance(const char* a, int la, const char* b, int lb, int band, int maxEd);

enum class OvKind { None, Dovetail, BContainedInA, AContainedInB };

struct OvResult {
    OvKind kind = OvKind::None;
    int len = 0;
    int ed = 0;
    float identity = 0.f;
};

OvResult alignOverlap(const string& A, const string& Bp, int d, const Params& p);

struct OverlapRec {
    uint32_t a, b;
    int32_t d;
    float identity;
    uint8_t rc;
};

}
