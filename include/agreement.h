#pragma once

#include <string>
#include <vector>

#include "mutations.h"
#include "utils.h"

namespace dna {

using namespace std;

size_t polishRound(vector<string>& contigs, const vector<Read>& reads, const Params& p);

size_t variantPass(const vector<string>& contigs, const vector<Read>& reads, const Params& p,
                   vector<Variant>& variants, vector<uint8_t>& mapped);

bool alignToContig(const string& q, const string& C, int x, int band, int maxCost,
                   vector<char>& ops, int& startCol, int& cost);

}
