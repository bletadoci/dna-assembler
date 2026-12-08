#pragma once

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <string>
#include <thread>
#include <vector>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <psapi.h>
#endif

namespace dna {

using namespace std;

struct Params {
    int k = 16;
    int w = 6;
    int minOverlap = 50;
    double maxErr = 0.10;
    bool adaptErr = true;
    double adaptErrLimit = 0.15;
    int minHits = 2;
    int maxOcc = 100;
    bool adaptOcc = true;
    int adaptOccFactor = 4;
    int clusterGap = 8;
    int fuzz = 10;
    double ambiguity = 0.90;
    int minContigReads = 3;
    int minContigLen = 150;
    int polishRounds = 2;
    int mapBand = 12;
    double mapErr = 0.20;
    int minVarSupport = 4;
    double minVarFrac = 0.20;
    int threads = 0;
};

struct Read {
    string name;
    string seq;
    string qual;
};

inline int baseCode(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}
inline char baseChar(int code) { return "ACGT"[code & 3]; }

inline char complementBase(char c) {
    switch (c) {
        case 'A': return 'T';
        case 'C': return 'G';
        case 'G': return 'C';
        case 'T': return 'A';
        default: return 'A';
    }
}

inline void revcompInto(const string& s, string& out) {
    out.resize(s.size());
    const size_t n = s.size();
    for (size_t i = 0; i < n; i++) out[n - 1 - i] = complementBase(s[i]);
}
inline string revcomp(const string& s) {
    string r;
    revcompInto(s, r);
    return r;
}

inline void normalizeRead(Read& r) {
    for (size_t i = 0; i < r.seq.size(); i++) {
        int c = baseCode(r.seq[i]);
        if (c < 0) {
            r.seq[i] = 'A';
            if (i < r.qual.size()) r.qual[i] = '!';
        } else {
            r.seq[i] = baseChar(c);
        }
    }
}

inline bool loadReads(const string& path, vector<Read>& out, string& err) {
    ifstream in(path, ios::binary);
    if (!in) {
        err = "cannot open " + path;
        return false;
    }
    string line;
    auto chomp = [](string& s) {
        while (!s.empty() && (s.back() == '\r' || s.back() == '\n' || s.back() == ' ' || s.back() == '\t'))
            s.pop_back();
    };
    if (!getline(in, line)) return true;
    if (line.rfind("\xEF\xBB\xBF", 0) == 0) line.erase(0, 3);
    chomp(line);
    while (in || !line.empty()) {
        if (line.empty()) {
            if (!getline(in, line)) break;
            chomp(line);
            continue;
        }
        if (line[0] == '>') {
            Read r;
            r.name = line.substr(1);
            while (getline(in, line)) {
                chomp(line);
                if (!line.empty() && line[0] == '>') break;
                r.seq += line;
                line.clear();
            }
            normalizeRead(r);
            out.push_back(move(r));
            if (line.empty()) break;
        } else if (line[0] == '@') {
            Read r;
            r.name = line.substr(1);
            string plus;
            if (!getline(in, r.seq) || !getline(in, plus) || !getline(in, r.qual)) {
                err = "file ends in the middle of read " + r.name;
                return false;
            }
            if (plus.empty() || plus[0] != '+') {
                err = "missing '+' line for read " + r.name;
                return false;
            }
            chomp(r.seq);
            chomp(r.qual);
            if (r.qual.size() != r.seq.size()) {
                err = "quality length mismatch for read " + r.name;
                return false;
            }
            normalizeRead(r);
            out.push_back(move(r));
            if (!getline(in, line)) break;
            chomp(line);
        } else {
            Read r;
            r.name = "r" + to_string(out.size());
            r.seq = line;
            normalizeRead(r);
            out.push_back(move(r));
            if (!getline(in, line)) break;
            chomp(line);
        }
    }
    return true;
}

inline bool writeFasta(const string& path, const vector<Read>& reads) {
    ofstream o(path, ios::binary);
    if (!o) return false;
    for (const auto& r : reads) {
        o << '>' << r.name << '\n';
        for (size_t i = 0; i < r.seq.size(); i += 80) o << r.seq.substr(i, 80) << '\n';
        if (r.seq.empty()) o << '\n';
    }
    return true;
}

inline bool writeFastq(const string& path, const vector<Read>& reads) {
    ofstream o(path, ios::binary);
    if (!o) return false;
    for (const auto& r : reads) {
        o << '@' << r.name << '\n' << r.seq << "\n+\n";
        if (r.qual.size() == r.seq.size()) o << r.qual << '\n';
        else o << string(r.seq.size(), 'I') << '\n';
    }
    return true;
}

inline uint32_t baseWeight(const string& qual, size_t i) {
    if (i >= qual.size()) return 10;
    int q = qual[i] - 33;
    if (q < 1) q = 1;
    if (q > 40) q = 40;
    return (uint32_t)q;
}

inline uint64_t mix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

struct Rng {
    uint64_t s;
    explicit Rng(uint64_t seed = 1) : s(seed) {}
    uint64_t next() { return mix64(s += 0x9e3779b97f4a7c15ULL); }
    double uniform() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
    uint64_t below(uint64_t n) { return n ? next() % n : 0; }
    double normal() {
        double u1 = uniform(), u2 = uniform();
        if (u1 < 1e-12) u1 = 1e-12;
        return sqrt(-2.0 * log(u1)) * cos(6.283185307179586 * u2);
    }
};

inline double nowSec() {
    using namespace chrono;
    return duration<double>(steady_clock::now().time_since_epoch()).count();
}

struct Timer {
    double t0 = nowSec();
    double elapsed() const { return nowSec() - t0; }
    double lap() {
        double t = nowSec();
        double d = t - t0;
        t0 = t;
        return d;
    }
};

inline size_t peakMemoryBytes() {
#ifdef _WIN32
    PROCESS_MEMORY_COUNTERS pmc;
    if (GetProcessMemoryInfo(GetCurrentProcess(), &pmc, sizeof(pmc))) return pmc.PeakWorkingSetSize;
    return 0;
#else
    ifstream f("/proc/self/status");
    string line;
    while (getline(f, line)) {
        if (line.rfind("VmHWM:", 0) == 0) return (size_t)stoull(line.substr(6)) * 1024;
    }
    return 0;
#endif
}

inline int resolveThreads(int t) {
    if (t > 0) return t;
    unsigned h = thread::hardware_concurrency();
    return h ? (int)h : 1;
}

template <class F>
void parallelFor(size_t n, int threads, F f, size_t chunk = 128) {
    threads = resolveThreads(threads);
    if (threads <= 1 || n <= chunk) {
        if (n) f((size_t)0, n, 0);
        return;
    }
    atomic<size_t> cursor{0};
    auto worker = [&](int tid) {
        for (;;) {
            size_t b = cursor.fetch_add(chunk);
            if (b >= n) break;
            f(b, min(n, b + chunk), tid);
        }
    };
    vector<thread> pool;
    for (int t = 1; t < threads; t++) pool.emplace_back(worker, t);
    worker(0);
    for (auto& th : pool) th.join();
}

}
