#pragma once

#include <cstdint>
#include <iosfwd>
#include <string>
#include <vector>

namespace dna {

using namespace std;

struct Stats {
    size_t readsTotal = 0;
    size_t readsUnique = 0;
    size_t duplicatesRemoved = 0;
    size_t readsContained = 0;
    size_t readsInLayout = 0;
    size_t readsIncorporated = 0;
    size_t seeds = 0;
    size_t candidatePairs = 0;
    size_t naivePairs = 0;
    size_t overlapsAccepted = 0;
    double avgOverlapIdentity = 0;
    double avgOverlapLength = 0;
    double overlapErrorLimit = 0;
    int repeatLimit = 0;
    size_t edgesBefore = 0, edgesAfter = 0, links = 0, ambiguousJunctions = 0;
    size_t contigs = 0;
    size_t reconstructionLength = 0;
    size_t largestContig = 0;
    size_t n50 = 0;
    double tIndex = 0, tOverlap = 0, tGraph = 0, tLayout = 0, tPolish = 0, tVariants = 0, tTotal = 0;
    double peakMemoryMB = 0;
    bool hasReference = false;
    double identity = 0;
    long long editDistance = 0;
    long long refCovered = 0;
    long long refLength = 0;
    size_t misjoins = 0;
    bool hasTruth = false;
    size_t truthVariants = 0, detectedVariants = 0, tp = 0, fp = 0, fn = 0;
};

size_t computeN50(vector<size_t> lens);
void printStats(ostream& os, const Stats& s);
string statsCsvHeader();
string statsCsvRow(const Stats& s);

}
