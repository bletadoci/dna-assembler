// Shared helpers: parameters, reads, FASTA/FASTQ I/O, RNG, timing, threads.
#pragma once

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <functional>
#include <iostream>
#include <sstream>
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

// ---------------------------------------------------------------- parameters
struct Params {
    int k = 16;               // k-mer size (<= 31)
    int w = 6;                // minimizer window (k-mers per window)
    int minOverlap = 50;      // minimum overlap length (bases)
    double maxErr = 0.10;     // max edit rate inside an overlap
    int minHits = 2;          // min shared minimizers on one diagonal
    int maxOcc = 100;         // k-mers occurring more often are treated as repeats
    int clusterGap = 8;       // diagonal slack when clustering seed hits
    int fuzz = 10;            // transitive reduction slack
    double ambiguity = 0.90;  // second-best edge >= ambiguity*best => ambiguous junction
    int minContigReads = 3;   // contigs built from fewer reads are discarded
    int minContigLen = 150;   // contigs shorter than this are discarded at the end
    int polishRounds = 2;     // consensus rounds
    int mapBand = 12;         // band half-width when mapping reads to contigs
    double mapErr = 0.20;     // max edit rate to accept a read mapping
    int minVarSupport = 4;    // reads supporting a variant allele
    double minVarFrac = 0.20; // fraction of coverage supporting a variant allele
    int threads = 0;          // 0 = hardware concurrency
    bool verbose = false;
};

// -------------------------------------------------------------------- reads
struct Read {
    std::string name;
    std::string seq;   // upper-case ACGT
    std::string qual;  // Phred+33, empty when unknown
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

inline void revcompInto(const std::string& s, std::string& out) {
    out.resize(s.size());
    const size_t n = s.size();
    for (size_t i = 0; i < n; i++) out[n - 1 - i] = complementBase(s[i]);
}
inline std::string revcomp(const std::string& s) {
    std::string r;
    revcompInto(s, r);
    return r;
}

// Keep only ACGT; anything else becomes 'A' with minimal quality.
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

inline bool loadReads(const std::string& path, std::vector<Read>& out, std::string& err) {
    std::ifstream in(path, std::ios::binary);
    if (!in) {
        err = "cannot open " + path;
        return false;
    }
    std::string line;
    auto chomp = [](std::string& s) {
        while (!s.empty() && (s.back() == '\r' || s.back() == '\n')) s.pop_back();
    };
    if (!std::getline(in, line)) return true;  // empty file
    chomp(line);
    while (in || !line.empty()) {
        if (line.empty()) {
            if (!std::getline(in, line)) break;
            chomp(line);
            continue;
        }
        if (line[0] == '>') {
            Read r;
            r.name = line.substr(1);
            while (std::getline(in, line)) {
                chomp(line);
                if (!line.empty() && line[0] == '>') break;
                r.seq += line;
                line.clear();
            }
            normalizeRead(r);
            out.push_back(std::move(r));
            if (line.empty()) break;
        } else if (line[0] == '@') {
            Read r;
            r.name = line.substr(1);
            std::string plus;
            if (!std::getline(in, r.seq)) break;
            if (!std::getline(in, plus)) break;
            if (!std::getline(in, r.qual)) break;
            chomp(r.seq);
            chomp(r.qual);
            if (r.qual.size() != r.seq.size()) {
                err = "quality length mismatch for read " + r.name;
                return false;
            }
            normalizeRead(r);
            out.push_back(std::move(r));
            if (!std::getline(in, line)) break;
            chomp(line);
        } else {
            // plain one-sequence-per-line format
            Read r;
            r.name = "r" + std::to_string(out.size());
            r.seq = line;
            normalizeRead(r);
            out.push_back(std::move(r));
            if (!std::getline(in, line)) break;
            chomp(line);
        }
    }
    return true;
}

inline bool writeFasta(const std::string& path, const std::vector<Read>& reads) {
    std::ofstream o(path, std::ios::binary);
    if (!o) return false;
    for (const auto& r : reads) {
        o << '>' << r.name << '\n';
        for (size_t i = 0; i < r.seq.size(); i += 80) o << r.seq.substr(i, 80) << '\n';
        if (r.seq.empty()) o << '\n';
    }
    return true;
}

inline bool writeFastq(const std::string& path, const std::vector<Read>& reads) {
    std::ofstream o(path, std::ios::binary);
    if (!o) return false;
    for (const auto& r : reads) {
        o << '@' << r.name << '\n' << r.seq << "\n+\n";
        if (r.qual.size() == r.seq.size()) o << r.qual << '\n';
        else o << std::string(r.seq.size(), 'I') << '\n';
    }
    return true;
}

// Phred weight of base i in a read (constant when qualities are unknown).
inline uint32_t baseWeight(const std::string& qual, size_t i) {
    if (i >= qual.size()) return 10;
    int q = qual[i] - 33;
    if (q < 1) q = 1;
    if (q > 40) q = 40;
    return (uint32_t)q;
}

// ------------------------------------------------------------------- random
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
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
    }
};

// ------------------------------------------------------------ time / memory
inline double nowSec() {
    using namespace std::chrono;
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
    std::ifstream f("/proc/self/status");
    std::string line;
    while (std::getline(f, line)) {
        if (line.rfind("VmHWM:", 0) == 0) return (size_t)std::stoull(line.substr(6)) * 1024;
    }
    return 0;
#endif
}

// ------------------------------------------------------------------ threads
inline int resolveThreads(int t) {
    if (t > 0) return t;
    unsigned h = std::thread::hardware_concurrency();
    return h ? (int)h : 1;
}

// Runs f(begin, end, threadId) over [0, n) in dynamically scheduled chunks.
template <class F>
void parallelFor(size_t n, int threads, F f, size_t chunk = 128) {
    threads = resolveThreads(threads);
    if (threads <= 1 || n <= chunk) {
        if (n) f((size_t)0, n, 0);
        return;
    }
    std::atomic<size_t> cursor{0};
    auto worker = [&](int tid) {
        for (;;) {
            size_t b = cursor.fetch_add(chunk);
            if (b >= n) break;
            f(b, std::min(n, b + chunk), tid);
        }
    };
    std::vector<std::thread> pool;
    for (int t = 1; t < threads; t++) pool.emplace_back(worker, t);
    worker(0);
    for (auto& th : pool) th.join();
}

}  // namespace dna
