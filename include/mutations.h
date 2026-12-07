// Variant representation, reference comparison and scoring against truth.
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "utils.h"

namespace dna {

// Conventions (0-based): SNP replaces base `pos`; DEL removes ref[pos, pos+len);
// INS inserts `alt` before base `pos`.
struct Variant {
    std::string type;    // "SNP", "INS", "DEL"
    int64_t pos = -1;    // reference coordinate (-1 = unknown)
    std::string ref;     // removed / replaced bases ("" for INS)
    std::string alt;     // inserted / new bases ("" for DEL)
    double freq = 1.0;   // allele frequency (1 = fixed difference)
    int support = 0;     // supporting reads (pileup calls)
    int depth = 0;       // coverage at the site (pileup calls)
    int contig = -1;     // contig index
    int64_t cpos = -1;   // contig coordinate (same convention)
    std::string source;  // "reference" (contig vs ref) or "pileup" (minor allele)
};

bool writeTruth(const std::string& path, const std::vector<Variant>& v);
bool readTruth(const std::string& path, std::vector<Variant>& v, std::string& err);
bool writeVariantsReport(const std::string& path, const std::vector<Variant>& v);

struct EvalResult {
    size_t truth = 0, detected = 0, tp = 0, fp = 0, fn = 0;
};
// A detected variant matches a truth variant of the same type; SNPs need the
// same position and alt. Indels may be off by `indelTol` (alignment ambiguity): with `ref`
// both must yield the same sequence, without it only the lengths are compared.
EvalResult evaluateVariants(const std::vector<Variant>& detected, const std::vector<Variant>& truth,
                            int indelTol = 5, const std::string* ref = nullptr);

struct ContigAlignment {
    bool ok = false;
    std::vector<Variant> variants;   // differences vs the reference
    std::vector<int32_t> cmap;       // contig position -> reference position (-1 if unaligned)
    int64_t editDistance = 0;        // edits inside the aligned part
    int64_t alignedBases = 0;        // contig bases that were aligned
    int64_t unalignedBases = 0;
    int64_t refStart = 0, refEnd = 0;
};

class ReferenceIndex {
public:
    ReferenceIndex(const std::string& ref, int k = 24);
    // +1 = contig matches forward, -1 = reverse complement, 0 = no match
    int orientation(const std::string& contig) const;
    // `contig` must already be in the reference orientation.
    ContigAlignment align(const std::string& contig) const;
    const std::string& reference() const { return ref_; }

private:
    std::string ref_;
    int k_;
    std::vector<std::pair<uint64_t, uint32_t>> kmers_;  // unique k-mers, sorted
    bool find(uint64_t key, uint32_t& pos) const;
    void matches(const std::string& s, std::vector<std::pair<uint32_t, uint32_t>>& out) const;
};

}  // namespace dna
