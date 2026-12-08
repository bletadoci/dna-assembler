#pragma once

#include <string>
#include <vector>

#include "mutations.h"
#include "stats.h"
#include "utils.h"

namespace dna {

using namespace std;

struct Contig {
    string name;
    string seq;
};

struct AssemblyResult {
    vector<Contig> contigs;
    vector<Variant> variants;
    Stats stats;
};

AssemblyResult assembleReads(vector<Read>& reads, const Params& p, const string* ref = nullptr,
                             const vector<Variant>* truth = nullptr);

}
