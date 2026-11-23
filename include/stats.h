// Reconstruction statistics and reporting.
#pragma once

#include <cstdint>
#include <iosfwd>
#include <string>
#include <vector>

namespace dna {

struct Stats {
    // input / reads
    size_t readsTotal = 0;
    size_t readsUnique = 0;
    size_t duplicatesRemoved = 0;
    size_t readsContained = 0;
    size_t readsInLayout = 0;    // reads placed by the overlap graph
    size_t readsIncorporated = 0;  // reads (incl. duplicates) mapped to the final contigs
    // candidate generation / overlaps
    size_t seeds = 0;
    size_t candidatePairs = 0;   // pairs that were actually aligned
    size_t naivePairs = 0;       // n(n-1)/2
    size_t overlapsAccepted = 0; // dovetail + containment
    double avgOverlapIdentity = 0;
    double avgOverlapLength = 0;
    // graph
    size_t edgesBefore = 0, edgesAfter = 0, links = 0, ambiguousJunctions = 0;
    // result
    size_t contigs = 0;
    size_t reconstructionLength = 0;
    size_t largestContig = 0;
    size_t n50 = 0;
    // timing (seconds) and memory
    double tIndex = 0, tOverlap = 0, tGraph = 0, tLayout = 0, tPolish = 0, tVariants = 0, tTotal = 0;
    double peakMemoryMB = 0;
    // evaluation against a reference / truth (when provided)
    bool hasReference = false;
    double identity = 0;           // 1 - editDistance / reference length
    long long editDistance = 0;
    long long refCovered = 0;
    long long refLength = 0;
    bool hasTruth = false;
    size_t truthVariants = 0, detectedVariants = 0, tp = 0, fp = 0, fn = 0;
};

size_t computeN50(std::vector<size_t> lens);
void printStats(std::ostream& os, const Stats& s);
// One CSV row (and its header) for scalability runs.
std::string statsCsvHeader();
std::string statsCsvRow(const Stats& s);

}  // namespace dna
