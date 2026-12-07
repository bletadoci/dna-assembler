#include "mutations.h"

#include <algorithm>
#include <fstream>
#include <sstream>

namespace dna {

// ------------------------------------------------------------------ file I/O
static std::string dash(const std::string& s) { return s.empty() ? "-" : s; }
static std::string undash(const std::string& s) { return s == "-" ? std::string() : s; }

bool writeTruth(const std::string& path, const std::vector<Variant>& v) {
    std::ofstream o(path);
    if (!o) return false;
    o << "#type\tpos\tref\talt\tfreq\n";
    for (const auto& x : v) o << x.type << '\t' << x.pos << '\t' << dash(x.ref) << '\t' << dash(x.alt) << '\t' << x.freq << '\n';
    return true;
}

bool readTruth(const std::string& path, std::vector<Variant>& v, std::string& err) {
    std::ifstream in(path);
    if (!in) {
        err = "cannot open " + path;
        return false;
    }
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream ss(line);
        Variant x;
        std::string ref, alt;
        if (!(ss >> x.type >> x.pos >> ref >> alt)) {
            err = "bad truth line: " + line;
            return false;
        }
        if (!(ss >> x.freq)) x.freq = 1.0;
        x.ref = undash(ref);
        x.alt = undash(alt);
        v.push_back(x);
    }
    return true;
}

bool writeVariantsReport(const std::string& path, const std::vector<Variant>& v) {
    std::ofstream o(path);
    if (!o) return false;
    o << "#type\tref_pos\tcontig\tcontig_pos\tref\talt\tfreq\tsupport\tdepth\tsource\n";
    for (const auto& x : v)
        o << x.type << '\t' << x.pos << '\t' << x.contig << '\t' << x.cpos << '\t' << dash(x.ref) << '\t' << dash(x.alt)
          << '\t' << x.freq << '\t' << x.support << '\t' << x.depth << '\t' << x.source << '\n';
    return true;
}

// -------------------------------------------------------------- evaluation
// True if applying either indel to the reference gives the same sequence.
static bool sameEdit(const Variant& a, const Variant& b, const std::string& ref) {
    const size_t aPos = (size_t)a.pos, bPos = (size_t)b.pos;
    const size_t lo = std::min(aPos, bPos), hi = std::max(aPos + a.ref.size(), bPos + b.ref.size());
    if (hi > ref.size()) return false;
    auto apply = [&](const Variant& v, size_t pos) {
        return ref.substr(lo, pos - lo) + v.alt + ref.substr(pos + v.ref.size(), hi - pos - v.ref.size());
    };
    return apply(a, aPos) == apply(b, bPos);
}

EvalResult evaluateVariants(const std::vector<Variant>& detected, const std::vector<Variant>& truth, int indelTol,
                            const std::string* ref) {
    EvalResult r;
    r.truth = truth.size();
    r.detected = detected.size();
    std::vector<size_t> order(truth.size());
    for (size_t i = 0; i < order.size(); i++) order[i] = i;
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return truth[a].pos < truth[b].pos; });
    std::vector<uint8_t> matched(truth.size(), 0);
    size_t duplicates = 0;
    for (const auto& d : detected) {
        bool found = false, dup = false;
        if (d.pos >= 0) {
            const int tol = d.type == "SNP" ? 0 : indelTol;
            auto it = std::lower_bound(order.begin(), order.end(), d.pos - tol,
                                       [&](size_t idx, int64_t v) { return truth[idx].pos < v; });
            for (; it != order.end() && truth[*it].pos <= d.pos + tol; ++it) {
                const Variant& t = truth[*it];
                if (t.type != d.type) continue;
                const bool same = d.type == "SNP"   ? t.alt == d.alt
                                  : ref             ? sameEdit(d, t, *ref)
                                  : d.type == "INS" ? t.alt.size() == d.alt.size()
                                                    : t.ref.size() == d.ref.size();
                if (!same) continue;
                if (matched[*it]) {
                    dup = true;
                    continue;
                }
                matched[*it] = 1;
                found = true;
                break;
            }
        }
        if (found) r.tp++;
        else if (dup) duplicates++;
        else r.fp++;
    }
    r.fn = truth.size() - r.tp;
    r.detected -= duplicates;
    return r;
}

// ---------------------------------------------------------- reference index
namespace {

uint64_t kmerMask(int k) { return (1ULL << (2 * k)) - 1; }

// Global edit-distance alignment of a (contig slice) vs b (reference slice) with traceback.
// ops: 'M' pair, 'I' extra char in a, 'D' extra char in b. Returns false if too large.
bool globalAlign(const char* a, size_t m, const char* b, size_t n, std::vector<char>& ops) {
    ops.clear();
    if ((double)(m + 1) * (double)(n + 1) > 16e6) return false;
    std::vector<uint8_t> dir((m + 1) * (n + 1), 0);
    std::vector<int> prev(n + 1), cur(n + 1);
    for (size_t j = 0; j <= n; j++) {
        prev[j] = (int)j;
        dir[j] = 2;
    }
    for (size_t i = 1; i <= m; i++) {
        cur[0] = (int)i;
        dir[i * (n + 1)] = 1;
        for (size_t j = 1; j <= n; j++) {
            int best = prev[j - 1] + (a[i - 1] != b[j - 1]);
            uint8_t d = 0;
            if (prev[j] + 1 < best) {
                best = prev[j] + 1;
                d = 1;
            }
            if (cur[j - 1] + 1 < best) {
                best = cur[j - 1] + 1;
                d = 2;
            }
            cur[j] = best;
            dir[i * (n + 1) + j] = d;
        }
        std::swap(prev, cur);
    }
    size_t i = m, j = n;
    while (i > 0 || j > 0) {
        const uint8_t d = dir[i * (n + 1) + j];
        if (i > 0 && j > 0 && d == 0) {
            ops.push_back('M');
            i--;
            j--;
        } else if (i > 0 && (d == 1 || j == 0)) {
            ops.push_back('I');
            i--;
        } else {
            ops.push_back('D');
            j--;
        }
    }
    std::reverse(ops.begin(), ops.end());
    return true;
}

// The aligner can split one indel into two around a few matching bases. Merges `b` into `a`
// only if a single indel yields exactly the same sequence; otherwise returns false.
bool mergeSplitIndel(Variant& a, const Variant& b, const std::string& ref) {
    if (a.type != b.type || a.type == "SNP") return false;
    const bool ins = a.type == "INS";
    const int64_t gap = b.pos - a.pos - (int64_t)a.ref.size();            // matching bases between them
    const int64_t contigGap = b.cpos - a.cpos - (int64_t)a.alt.size();
    if (gap < 0 || gap > 2 || gap != contigGap) return false;
    const std::string matched = ref.substr((size_t)(a.pos + (int64_t)a.ref.size()), (size_t)gap);

    if (ins) {
        const std::string joined = a.alt + matched + b.alt;
        const size_t len = a.alt.size() + b.alt.size();
        if (joined.compare(len, std::string::npos, matched) == 0) {  // insertion before the matched bases
            a.alt = joined.substr(0, len);
        } else if (joined.compare(0, (size_t)gap, matched) == 0) {  // insertion after them
            a.alt = joined.substr((size_t)gap);
            a.pos += gap;
            a.cpos += gap;
        } else {
            return false;
        }
    } else {
        const size_t len = a.ref.size() + b.ref.size();
        if (ref.compare((size_t)a.pos + len, (size_t)gap, matched) == 0) {  // delete first, keep the tail
            a.ref = ref.substr((size_t)a.pos, len);
        } else if (ref.compare((size_t)a.pos, (size_t)gap, matched) == 0) {  // keep the head, delete after
            a.pos += gap;
            a.cpos += gap;
            a.ref = ref.substr((size_t)a.pos, len);
        } else {
            return false;
        }
    }
    return true;
}

}  // namespace

ReferenceIndex::ReferenceIndex(const std::string& ref, int k) : ref_(ref), k_(std::min(k, 31)) {
    const int n = (int)ref_.size();
    std::vector<std::pair<uint64_t, uint32_t>> all;
    all.reserve(n > k_ ? n - k_ + 1 : 0);
    uint64_t f = 0;
    for (int i = 0; i < n; i++) {
        int c = baseCode(ref_[i]);
        f = ((f << 2) | (uint64_t)(c < 0 ? 0 : c)) & kmerMask(k_);
        if (i >= k_ - 1) all.push_back({f, (uint32_t)(i - k_ + 1)});
    }
    std::sort(all.begin(), all.end());
    for (size_t i = 0; i < all.size();) {
        size_t j = i;
        while (j < all.size() && all[j].first == all[i].first) j++;
        if (j - i == 1) kmers_.push_back(all[i]);
        i = j;
    }
}

bool ReferenceIndex::find(uint64_t key, uint32_t& pos) const {
    auto it = std::lower_bound(kmers_.begin(), kmers_.end(), key,
                               [](const std::pair<uint64_t, uint32_t>& e, uint64_t v) { return e.first < v; });
    if (it == kmers_.end() || it->first != key) return false;
    pos = it->second;
    return true;
}

void ReferenceIndex::matches(const std::string& s, std::vector<std::pair<uint32_t, uint32_t>>& out) const {
    out.clear();
    uint64_t f = 0;
    for (int i = 0; i < (int)s.size(); i++) {
        int c = baseCode(s[i]);
        f = ((f << 2) | (uint64_t)(c < 0 ? 0 : c)) & kmerMask(k_);
        if (i >= k_ - 1) {
            uint32_t rp;
            if (find(f, rp)) out.push_back({(uint32_t)(i - k_ + 1), rp});
        }
    }
}

int ReferenceIndex::orientation(const std::string& contig) const {
    std::vector<std::pair<uint32_t, uint32_t>> m;
    matches(contig, m);
    const size_t fw = m.size();
    matches(revcomp(contig), m);
    const size_t rv = m.size();
    if (fw == 0 && rv == 0) return 0;
    return fw >= rv ? 1 : -1;
}

ContigAlignment ReferenceIndex::align(const std::string& contig) const {
    ContigAlignment res;
    const int k = k_;
    const int64_t nc = (int64_t)contig.size(), nr = (int64_t)ref_.size();
    res.cmap.assign(contig.size(), -1);
    std::vector<std::pair<uint32_t, uint32_t>> M;
    matches(contig, M);
    if (M.empty()) {
        res.unalignedBases = nc;
        return res;
    }

    // longest chain with increasing reference position
    std::vector<int> tails, prevIdx(M.size(), -1);
    for (size_t i = 0; i < M.size(); i++) {
        size_t lo = 0, hi = tails.size();
        while (lo < hi) {
            size_t mid = (lo + hi) / 2;
            if (M[tails[mid]].second < M[i].second) lo = mid + 1;
            else hi = mid;
        }
        if (lo > 0) prevIdx[i] = tails[lo - 1];
        if (lo == tails.size()) tails.push_back((int)i);
        else tails[lo] = (int)i;
    }
    std::vector<std::pair<int64_t, int64_t>> chain;
    for (int i = tails.back(); i >= 0; i = prevIdx[i]) chain.push_back({M[i].first, M[i].second});
    std::reverse(chain.begin(), chain.end());

    // non-overlapping anchors
    std::vector<std::pair<int64_t, int64_t>> sel;
    for (const auto& a : chain) {
        if (sel.empty() || (a.first >= sel.back().first + k && a.second >= sel.back().second + k)) sel.push_back(a);
    }

    int64_t refLo = nr, refHi = 0;
    std::vector<char> ops;
    auto emit = [&](const std::vector<char>& o, int64_t c0, int64_t r0) {
        int64_t c = c0, r = r0;
        for (size_t i = 0; i < o.size();) {
            if (o[i] == 'M') {
                res.cmap[c] = (int32_t)r;
                if (contig[c] != ref_[r]) {
                    Variant v;
                    v.type = "SNP";
                    v.pos = r;
                    v.cpos = c;
                    v.ref = std::string(1, ref_[r]);
                    v.alt = std::string(1, contig[c]);
                    v.source = "reference";
                    res.variants.push_back(v);
                    res.editDistance++;
                }
                c++;
                r++;
                res.alignedBases++;
                i++;
            } else {
                size_t j = i;
                while (j < o.size() && o[j] == o[i]) j++;
                const int64_t len = (int64_t)(j - i);
                Variant v;
                v.source = "reference";
                v.pos = r;
                v.cpos = c;
                if (o[i] == 'I') {
                    v.type = "INS";
                    v.alt = contig.substr(c, len);
                    c += len;
                    res.alignedBases += len;
                } else {
                    v.type = "DEL";
                    v.ref = ref_.substr(r, len);
                    r += len;
                }
                res.editDistance += len;
                if (res.variants.empty() || !mergeSplitIndel(res.variants.back(), v, ref_)) res.variants.push_back(v);
                i = j;
            }
        }
        refLo = std::min(refLo, r0);
        refHi = std::max(refHi, r);
    };
    auto exact = [&](int64_t c, int64_t r, int64_t len) {
        for (int64_t t = 0; t < len; t++) res.cmap[c + t] = (int32_t)(r + t);
        res.alignedBases += len;
        refLo = std::min(refLo, r);
        refHi = std::max(refHi, r + len);
    };
    auto gap = [&](int64_t c0, int64_t c1, int64_t r0, int64_t r1) {
        const int64_t m = c1 - c0, n = r1 - r0;
        if (m <= 0 && n <= 0) return;
        if (globalAlign(contig.data() + c0, (size_t)std::max<int64_t>(m, 0), ref_.data() + r0,
                        (size_t)std::max<int64_t>(n, 0), ops)) {
            emit(ops, c0, r0);
        } else {
            res.editDistance += std::max(m, n);  // too large to align exactly
            res.unalignedBases += m;
        }
    };

    // left flank
    {
        const int64_t m = std::min<int64_t>({sel[0].first, sel[0].second, 1000});
        res.unalignedBases += sel[0].first - m;
        gap(sel[0].first - m, sel[0].first, sel[0].second - m, sel[0].second);
    }
    for (size_t i = 0; i < sel.size(); i++) {
        exact(sel[i].first, sel[i].second, k);
        if (i + 1 < sel.size()) gap(sel[i].first + k, sel[i + 1].first, sel[i].second + k, sel[i + 1].second);
    }
    {
        const int64_t ce = sel.back().first + k, re = sel.back().second + k;
        const int64_t m = std::min<int64_t>({nc - ce, nr - re, 1000});
        gap(ce, ce + m, re, re + m);
        res.unalignedBases += (nc - ce) - m;
    }
    res.refStart = refLo;
    res.refEnd = refHi;
    res.ok = true;
    return res;
}

}  // namespace dna
