#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "utils.h"

namespace dna {

using namespace std;

struct Variant {
    string type;
    int64_t pos = -1;
    string ref;
    string alt;
    double freq = 1.0;
    int support = 0;
    int depth = 0;
    int contig = -1;
    int64_t cpos = -1;
    string source;
};

bool writeTruth(const string& path, const vector<Variant>& v);
bool readTruth(const string& path, vector<Variant>& v, string& err);
bool writeVariantsReport(const string& path, const vector<Variant>& v);

struct EvalResult {
    size_t truth = 0, detected = 0, tp = 0, fp = 0, fn = 0;
};
EvalResult evaluateVariants(const vector<Variant>& detected, const vector<Variant>& truth, const string& ref,
                            int indelTol = 5);

struct Jump {
    int64_t refFrom, refTo, cpos;
};

struct ContigAlignment {
    bool ok = false;
    vector<Variant> variants;
    vector<int32_t> cmap;
    int64_t editDistance = 0;
    int64_t refStart = 0, refEnd = 0;
    vector<pair<int64_t, int64_t>> spans;
    vector<uint8_t> reversed;
    size_t misjoins = 0;
    vector<Jump> jumps;

    void toReference(Variant& v) const;
};

class ReferenceIndex {
public:
    ReferenceIndex(const string& ref, int k = 24);
    int orientation(const string& contig) const;
    ContigAlignment align(const string& contig) const;

private:
    ContigAlignment alignBlock(const string& block, int64_t minDiag, int64_t maxDiag) const;
    string ref_;
    int k_;
    vector<pair<uint64_t, uint32_t>> kmers_;
    bool find(uint64_t key, uint32_t& pos) const;
    void matches(const string& s, vector<pair<uint32_t, uint32_t>>& out) const;
};

}
