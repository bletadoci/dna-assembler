#include "mutations.h"

#include <algorithm>
#include <fstream>
#include <sstream>

using namespace std;

namespace dna {

static string dash(const string& s) { return s.empty() ? "-" : s; }
static string undash(const string& s) { return s == "-" ? string() : s; }

bool writeTruth(const string& path, const vector<Variant>& v) {
    ofstream o(path);
    if (!o) return false;
    o << "#type\tpos\tref\talt\tfreq\n";
    for (const auto& x : v) o << x.type << '\t' << x.pos << '\t' << dash(x.ref) << '\t' << dash(x.alt) << '\t' << x.freq << '\n';
    return true;
}

bool readTruth(const string& path, vector<Variant>& v, string& err) {
    ifstream in(path);
    if (!in) {
        err = "cannot open " + path;
        return false;
    }
    string line;
    while (getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        istringstream ss(line);
        Variant x;
        string ref, alt;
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

bool writeVariantsReport(const string& path, const vector<Variant>& v) {
    ofstream o(path);
    if (!o) return false;
    o << "#type\tref_pos\tcontig\tcontig_pos\tref\talt\tfreq\tsupport\tdepth\tsource\n";
    for (const auto& x : v)
        o << x.type << '\t' << x.pos << '\t' << x.contig << '\t' << x.cpos << '\t' << dash(x.ref) << '\t' << dash(x.alt)
          << '\t' << x.freq << '\t' << x.support << '\t' << x.depth << '\t' << x.source << '\n';
    return true;
}

static bool sameEdit(const Variant& a, const Variant& b, const string& ref) {
    const size_t aPos = (size_t)a.pos, bPos = (size_t)b.pos;
    const size_t lo = min(aPos, bPos), hi = max(aPos + a.ref.size(), bPos + b.ref.size());
    if (hi > ref.size()) return false;
    auto apply = [&](const Variant& v, size_t pos) {
        return ref.substr(lo, pos - lo) + v.alt + ref.substr(pos + v.ref.size(), hi - pos - v.ref.size());
    };
    return apply(a, aPos) == apply(b, bPos);
}

EvalResult evaluateVariants(const vector<Variant>& detected, const vector<Variant>& truth, const string& ref,
                            int indelTol) {
    EvalResult r;
    r.truth = truth.size();
    r.detected = detected.size();
    vector<size_t> order(truth.size());
    for (size_t i = 0; i < order.size(); i++) order[i] = i;
    sort(order.begin(), order.end(), [&](size_t a, size_t b) { return truth[a].pos < truth[b].pos; });
    vector<uint8_t> matched(truth.size(), 0);
    size_t duplicates = 0;
    for (const auto& d : detected) {
        bool found = false, dup = false;
        if (d.pos >= 0) {
            const int tol = d.type == "SNP" ? 0 : indelTol;
            auto it = lower_bound(order.begin(), order.end(), d.pos - tol,
                                       [&](size_t idx, int64_t v) { return truth[idx].pos < v; });
            for (; it != order.end() && truth[*it].pos <= d.pos + tol; ++it) {
                const Variant& t = truth[*it];
                if (t.type != d.type) continue;
                const bool same = d.type == "SNP" ? t.alt == d.alt : sameEdit(d, t, ref);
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

namespace {

uint64_t kmerMask(int k) { return (1ULL << (2 * k)) - 1; }

bool globalAlign(const char* a, size_t m, const char* b, size_t n, vector<char>& ops, bool freeStart,
                 bool freeEnd, size_t& skipped) {
    ops.clear();
    skipped = 0;
    if ((double)(m + 1) * (double)(n + 1) > 16e6) return false;
    vector<uint8_t> dir((m + 1) * (n + 1), 0);
    vector<int> prev(n + 1), cur(n + 1);
    for (size_t j = 0; j <= n; j++) {
        prev[j] = freeStart ? 0 : (int)j;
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
        swap(prev, cur);
    }
    size_t i = m, j = n;
    if (freeEnd) {
        auto offset = [&](size_t x) { return x > m ? x - m : m - x; };
        for (size_t x = 0; x <= n; x++)
            if (prev[x] < prev[j] || (prev[x] == prev[j] && offset(x) < offset(j))) j = x;
    }
    while (i > 0 || (j > 0 && !freeStart)) {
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
    if (freeStart) skipped = j;
    reverse(ops.begin(), ops.end());
    return true;
}

bool mergeSplitIndel(Variant& a, const Variant& b, const string& ref) {
    if (a.type != b.type || a.type == "SNP") return false;
    const bool ins = a.type == "INS";
    const int64_t gap = b.pos - a.pos - (int64_t)a.ref.size();
    const int64_t contigGap = b.cpos - a.cpos - (int64_t)a.alt.size();
    if (gap < 0 || gap > 2 || gap != contigGap) return false;
    const string matched = ref.substr((size_t)(a.pos + (int64_t)a.ref.size()), (size_t)gap);

    if (ins) {
        const string joined = a.alt + matched + b.alt;
        const size_t len = a.alt.size() + b.alt.size();
        if (joined.compare(len, string::npos, matched) == 0) {
            a.alt = joined.substr(0, len);
        } else if (joined.compare(0, (size_t)gap, matched) == 0) {
            a.alt = joined.substr((size_t)gap);
            a.pos += gap;
            a.cpos += gap;
        } else {
            return false;
        }
    } else {
        const size_t len = a.ref.size() + b.ref.size();
        if (ref.compare((size_t)a.pos + len, (size_t)gap, matched) == 0) {
            a.ref = ref.substr((size_t)a.pos, len);
        } else if (ref.compare((size_t)a.pos, (size_t)gap, matched) == 0) {
            a.pos += gap;
            a.cpos += gap;
            a.ref = ref.substr((size_t)a.pos, len);
        } else {
            return false;
        }
    }
    return true;
}

}

ReferenceIndex::ReferenceIndex(const string& ref, int k) : ref_(ref), k_(min(k, 31)) {
    const int n = (int)ref_.size();
    vector<pair<uint64_t, uint32_t>> all;
    all.reserve(n > k_ ? n - k_ + 1 : 0);
    uint64_t f = 0;
    for (int i = 0; i < n; i++) {
        int c = baseCode(ref_[i]);
        f = ((f << 2) | (uint64_t)(c < 0 ? 0 : c)) & kmerMask(k_);
        if (i >= k_ - 1) all.push_back({f, (uint32_t)(i - k_ + 1)});
    }
    sort(all.begin(), all.end());
    for (size_t i = 0; i < all.size();) {
        size_t j = i;
        while (j < all.size() && all[j].first == all[i].first) j++;
        if (j - i == 1) kmers_.push_back(all[i]);
        i = j;
    }
}

bool ReferenceIndex::find(uint64_t key, uint32_t& pos) const {
    auto it = lower_bound(kmers_.begin(), kmers_.end(), key,
                               [](const pair<uint64_t, uint32_t>& e, uint64_t v) { return e.first < v; });
    if (it == kmers_.end() || it->first != key) return false;
    pos = it->second;
    return true;
}

void ReferenceIndex::matches(const string& s, vector<pair<uint32_t, uint32_t>>& out) const {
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

int ReferenceIndex::orientation(const string& contig) const {
    vector<pair<uint32_t, uint32_t>> m;
    matches(contig, m);
    const size_t fw = m.size();
    matches(revcomp(contig), m);
    const size_t rv = m.size();
    if (fw == 0 && rv == 0) return 0;
    return fw >= rv ? 1 : -1;
}

ContigAlignment ReferenceIndex::alignBlock(const string& contig, int64_t minDiag, int64_t maxDiag) const {
    ContigAlignment res;
    const int k = k_;
    const int64_t nc = (int64_t)contig.size(), nr = (int64_t)ref_.size();
    res.cmap.assign(contig.size(), -1);
    vector<pair<uint32_t, uint32_t>> M;
    matches(contig, M);
    M.erase(remove_if(M.begin(), M.end(),
                      [&](const pair<uint32_t, uint32_t>& m) {
                          const int64_t diag = (int64_t)m.second - (int64_t)m.first;
                          return diag < minDiag || diag > maxDiag;
                      }),
            M.end());
    if (M.empty()) {
        return res;
    }

    vector<int> tails, prevIdx(M.size(), -1);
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
    vector<pair<int64_t, int64_t>> chain;
    for (int i = tails.back(); i >= 0; i = prevIdx[i]) chain.push_back({M[i].first, M[i].second});
    reverse(chain.begin(), chain.end());

    vector<pair<int64_t, int64_t>> sel;
    for (const auto& a : chain) {
        if (sel.empty() || (a.first >= sel.back().first + k && a.second >= sel.back().second + k)) sel.push_back(a);
    }

    int64_t refLo = nr, refHi = 0;
    vector<char> ops;
    auto emit = [&](const vector<char>& o, int64_t c0, int64_t r0) {
        int64_t c = c0, r = r0;
        for (size_t i = 0; i < o.size();) {
            if (o[i] == 'M') {
                res.cmap[c] = (int32_t)r;
                if (contig[c] != ref_[r]) {
                    Variant v;
                    v.type = "SNP";
                    v.pos = r;
                    v.cpos = c;
                    v.ref = string(1, ref_[r]);
                    v.alt = string(1, contig[c]);
                    v.source = "reference";
                    res.variants.push_back(v);
                    res.editDistance++;
                }
                c++;
                r++;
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
        refLo = min(refLo, r0);
        refHi = max(refHi, r);
    };
    auto exact = [&](int64_t c, int64_t r, int64_t len) {
        for (int64_t t = 0; t < len; t++) res.cmap[c + t] = (int32_t)(r + t);
        refLo = min(refLo, r);
        refHi = max(refHi, r + len);
    };
    auto gap = [&](int64_t c0, int64_t c1, int64_t r0, int64_t r1, bool freeStart, bool freeEnd) {
        const int64_t m = c1 - c0, n = r1 - r0;
        if (m <= 0 && n <= 0) return;
        size_t skipped = 0;
        if (globalAlign(contig.data() + c0, (size_t)max<int64_t>(m, 0), ref_.data() + r0,
                        (size_t)max<int64_t>(n, 0), ops, freeStart, freeEnd, skipped)) {
            emit(ops, c0, r0 + (int64_t)skipped);
        } else {
            res.editDistance += max(m, n);
        }
    };

    const int64_t slack = 32;
    {
        const int64_t m = min<int64_t>({sel[0].first, sel[0].second, 1000});
        const int64_t n = min<int64_t>(sel[0].second, m + slack);
        if (m > 0) gap(sel[0].first - m, sel[0].first, sel[0].second - n, sel[0].second, true, false);
    }
    for (size_t i = 0; i < sel.size(); i++) {
        exact(sel[i].first, sel[i].second, k);
        if (i + 1 < sel.size())
            gap(sel[i].first + k, sel[i + 1].first, sel[i].second + k, sel[i + 1].second, false, false);
    }
    {
        const int64_t ce = sel.back().first + k, re = sel.back().second + k;
        const int64_t m = min<int64_t>({nc - ce, nr - re, 1000});
        const int64_t n = min<int64_t>(nr - re, m + slack);
        if (m > 0) gap(ce, ce + m, re, re + n, false, true);
    }
    res.refStart = refLo;
    res.refEnd = refHi;
    res.ok = true;
    return res;
}

namespace {

struct Segment {
    int64_t start, end, first, last, low, high;
    bool rev;
    size_t anchors;
};

const int64_t maxShift = 100;

bool continues(const Segment& a, const Segment& b) {
    return a.rev == b.rev && llabs(b.first - a.last) <= maxShift;
}

}

ContigAlignment ReferenceIndex::align(const string& contig) const {
    const int64_t n = (int64_t)contig.size(), k = k_, nr = (int64_t)ref_.size();
    vector<pair<uint32_t, uint32_t>> forward, backward;
    matches(contig, forward);
    matches(revcomp(contig), backward);

    auto join = [](vector<Segment>& list, const Segment& s) {
        if (!list.empty() && continues(list.back(), s)) {
            list.back().end = s.end;
            list.back().last = s.last;
            list.back().anchors += s.anchors;
            list.back().low = min(list.back().low, s.low);
            list.back().high = max(list.back().high, s.high);
        } else {
            list.push_back(s);
        }
    };
    vector<Segment> forwardRuns, backwardRuns;
    for (const auto& m : forward) {
        const int64_t c = m.first, d = (int64_t)m.second - c;
        join(forwardRuns, {c, c + k, d, d, d, d, false, 1});
    }
    for (auto m = backward.rbegin(); m != backward.rend(); ++m) {
        const int64_t c = n - k - (int64_t)m->first, d = (int64_t)m->second + c;
        join(backwardRuns, {c, c + k, d, d, d, d, true, 1});
    }
    vector<Segment> runs = forwardRuns;
    runs.insert(runs.end(), backwardRuns.begin(), backwardRuns.end());
    stable_sort(runs.begin(), runs.end(), [](const Segment& a, const Segment& b) { return a.anchors > b.anchors; });

    const size_t minAnchors = 2;
    vector<Segment> chosen, segments;
    for (const auto& r : runs) {
        if (r.anchors < minAnchors) break;
        bool covered = false;
        for (const auto& other : chosen)
            covered = covered || 2 * (min(r.end, other.end) - max(r.start, other.start)) > r.end - r.start;
        if (!covered) chosen.push_back(r);
    }
    sort(chosen.begin(), chosen.end(), [](const Segment& a, const Segment& b) { return a.start < b.start; });
    for (const auto& r : chosen) join(segments, r);

    auto mismatch = [&](const Segment& s, bool atEnd, int64_t i) {
        const int64_t d = atEnd ? s.last : s.first;
        const int64_t r = s.rev ? d + k - 1 - i : d + i;
        if (r < 0 || r >= nr) return 1;
        return (int)(contig[i] != (s.rev ? complementBase(ref_[r]) : ref_[r]));
    };
    vector<int64_t> cut = {0};
    for (size_t s = 0; s + 1 < segments.size(); s++) {
        const Segment &a = segments[s], &b = segments[s + 1];
        int64_t at = (a.end + b.start) / 2;
        if (b.start > a.end) {
            int64_t cost = 0;
            for (int64_t i = a.end; i < b.start; i++) cost += mismatch(b, false, i);
            int64_t best = cost;
            at = a.end;
            for (int64_t i = a.end; i < b.start; i++) {
                cost += mismatch(a, true, i) - mismatch(b, false, i);
                if (cost < best) {
                    best = cost;
                    at = i + 1;
                }
            }
        }
        cut.push_back(max(at, cut.back()));
    }
    cut.push_back(n);

    ContigAlignment res;
    res.cmap.assign(contig.size(), -1);
    res.reversed.assign(contig.size(), 0);
    res.misjoins = segments.size() > 1 ? segments.size() - 1 : 0;
    int64_t previousEnd = -1;
    for (size_t s = 0; s + 1 < cut.size(); s++) {
        const int64_t from = cut[s], len = cut[s + 1] - from;
        const bool rev = !segments.empty() && segments[s].rev;
        const string block = contig.substr((size_t)from, (size_t)len);
        int64_t minDiag = -nr - n, maxDiag = nr + n;
        if (!segments.empty()) {
            const int64_t shift = rev ? k - len - from : from;
            minDiag = segments[s].low + shift - maxShift;
            maxDiag = segments[s].high + shift + maxShift;
        }
        ContigAlignment part = alignBlock(rev ? revcomp(block) : block, minDiag, maxDiag);
        if (!part.ok) {
            previousEnd = -1;
            continue;
        }
        if (!rev && previousEnd >= 0 && part.refStart - previousEnd > maxShift)
            res.jumps.push_back({previousEnd, part.refStart, from});
        previousEnd = rev ? -1 : part.refEnd;
        res.ok = true;
        res.editDistance += part.editDistance;
        res.spans.push_back({part.refStart, part.refEnd});
        for (auto v : part.variants) {
            v.cpos = from + (rev ? len - v.cpos - (int64_t)v.alt.size() : v.cpos);
            res.variants.push_back(v);
        }
        for (int64_t j = 0; j < len; j++) {
            const int64_t c = from + (rev ? len - 1 - j : j);
            res.cmap[c] = part.cmap[j];
            res.reversed[c] = rev;
        }
    }
    return res;
}

void ContigAlignment::toReference(Variant& v) const {
    const int64_t c = v.cpos, size = (int64_t)cmap.size();
    if (c < 0 || c > size) return;
    const bool rev = c < size ? reversed[c] : c > 0 && reversed[c - 1];
    int64_t r = -1;
    if (v.type == "INS") {
        if (!rev && c < size) r = cmap[c];
        if (r < 0 && c > 0 && cmap[c - 1] >= 0) r = cmap[c - 1] + (rev ? 0 : 1);
    } else {
        const int64_t at = rev ? c + (int64_t)v.ref.size() - 1 : c;
        if (at < size) r = cmap[at];
    }
    v.pos = r;
    if (rev) {
        v.ref = revcomp(v.ref);
        v.alt = revcomp(v.alt);
    }
}

}
