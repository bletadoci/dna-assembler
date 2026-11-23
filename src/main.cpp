// dnaasm - DNA genome reconstruction from noisy sequencing reads.
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>

#include "assembler.h"
#include "simulator.h"
#include "stats.h"

using namespace dna;

namespace {

struct Args {
    std::map<std::string, std::string> kv;
    bool has(const std::string& k) const { return kv.count(k) > 0; }
    std::string str(const std::string& k, const std::string& d = "") const {
        auto it = kv.find(k);
        return it == kv.end() ? d : it->second;
    }
    double num(const std::string& k, double d) const {
        auto it = kv.find(k);
        return it == kv.end() ? d : std::atof(it->second.c_str());
    }
};

Args parseArgs(int argc, char** argv, int first) {
    Args a;
    for (int i = first; i < argc; i++) {
        std::string s = argv[i];
        if (s.rfind("--", 0) == 0) s = s.substr(2);
        else if (s.size() > 1 && s[0] == '-') s = s.substr(1);
        else continue;
        if (i + 1 < argc && argv[i + 1][0] != '-') a.kv[s] = argv[++i];
        else if (i + 1 < argc && argv[i + 1][0] == '-' && argv[i + 1][1] >= '0' && argv[i + 1][1] <= '9') a.kv[s] = argv[++i];
        else a.kv[s] = "1";
    }
    return a;
}

Params paramsFrom(const Args& a) {
    Params p;
    p.k = (int)a.num("k", p.k);
    p.w = (int)a.num("w", p.w);
    p.minOverlap = (int)a.num("min-overlap", p.minOverlap);
    p.maxErr = a.num("err", p.maxErr);
    p.minHits = (int)a.num("min-hits", p.minHits);
    p.maxOcc = (int)a.num("max-occ", p.maxOcc);
    p.threads = (int)a.num("threads", p.threads);
    p.polishRounds = (int)a.num("rounds", p.polishRounds);
    p.minVarSupport = (int)a.num("min-support", p.minVarSupport);
    p.minVarFrac = a.num("min-frac", p.minVarFrac);
    p.minContigLen = (int)a.num("min-contig", p.minContigLen);
    p.verbose = a.has("verbose");
    if (p.k < 8 || p.k > 31) {
        std::cerr << "k must be in [8, 31]\n";
        std::exit(2);
    }
    return p;
}

SimParams simFrom(const Args& a) {
    SimParams s;
    s.genomeLen = (size_t)a.num("genome", (double)s.genomeLen);
    s.numReads = (size_t)a.num("reads", 0);
    s.coverage = a.num("cov", s.coverage);
    s.readLenMean = (int)a.num("read-len", s.readLenMean);
    s.readLenSd = (int)a.num("read-sd", s.readLenSd);
    s.subRate = a.num("sub", s.subRate);
    s.insRate = a.num("ins", s.insRate);
    s.delRate = a.num("del", s.delRate);
    s.mutRate = a.num("mut-rate", s.mutRate);
    s.hetFrac = a.num("het-frac", s.hetFrac);
    s.dupRate = a.num("dup", s.dupRate);
    s.repeats = (int)a.num("repeats", s.repeats);
    s.repeatLen = (int)a.num("repeat-len", s.repeatLen);
    s.uneven = !a.has("even");
    s.qualities = !a.has("no-qual");
    s.seed = (uint64_t)a.num("seed", (double)s.seed);
    return s;
}

void usage() {
    std::cout << "dnaasm - DNA genome reconstruction from noisy reads\n\n"
                 "  dnaasm simulate --out data/sim --genome 100000 --cov 30 [--reads N] [--read-len 150]\n"
                 "                  [--sub 0.008 --ins 0.001 --del 0.001] [--mut-rate 0.001] [--het-frac 0.3]\n"
                 "                  [--repeats 2 --repeat-len 120] [--dup 0.02] [--even] [--no-qual] [--seed 1]\n"
                 "  dnaasm assemble --reads reads.fq [--ref ref.fa] [--truth truth.tsv] --out out/run\n"
                 "                  [-k 16] [-w 6] [--min-overlap 50] [--err 0.10] [--min-hits 2] [--threads T]\n"
                 "                  [--rounds 2] [--min-support 4] [--min-frac 0.2] [--min-contig 150]\n"
                 "  dnaasm bench    [--sizes 1000,5000,20000,100000] [--cov 30] [--read-len 150] [--csv bench.csv]\n";
}

int cmdSimulate(const Args& a) {
    SimParams sp = simFrom(a);
    const std::string prefix = a.str("out", "data/sim");
    SimData d = simulate(sp);
    if (!writeSimData(prefix, d, sp.qualities)) {
        std::cerr << "could not write files with prefix " << prefix << " (does the folder exist?)\n";
        return 1;
    }
    std::cout << "genome " << d.ref.size() << " bp, " << d.reads.size() << " reads, " << d.truth.size()
              << " planted variants -> " << prefix << ".{reads." << (sp.qualities ? "fq" : "fa")
              << ",ref.fa,truth.tsv}\n";
    return 0;
}

int cmdAssemble(const Args& a) {
    if (!a.has("reads")) {
        usage();
        return 2;
    }
    Params p = paramsFrom(a);
    std::vector<Read> reads;
    std::string err;
    if (!loadReads(a.str("reads"), reads, err)) {
        std::cerr << err << "\n";
        return 1;
    }
    std::string refSeq;
    bool haveRef = false;
    if (a.has("ref")) {
        std::vector<Read> r;
        if (!loadReads(a.str("ref"), r, err) || r.empty()) {
            std::cerr << "reference: " << err << "\n";
            return 1;
        }
        for (auto& x : r) refSeq += x.seq;
        haveRef = true;
    }
    std::vector<Variant> truth;
    bool haveTruth = false;
    if (a.has("truth")) {
        if (!readTruth(a.str("truth"), truth, err)) {
            std::cerr << err << "\n";
            return 1;
        }
        haveTruth = true;
    }
    std::cout << "loaded " << reads.size() << " reads\n";
    AssemblyResult res = assembleReads(reads, p, haveRef ? &refSeq : nullptr, haveTruth ? &truth : nullptr);

    const std::string out = a.str("out", "out");
    std::vector<Read> contigs;
    for (const auto& c : res.contigs) contigs.push_back({c.name, c.seq, ""});
    bool ok = writeFasta(out + ".contigs.fa", contigs);
    ok &= writeVariantsReport(out + ".variants.tsv", res.variants);
    std::ofstream so(out + ".stats.txt");
    if (so) printStats(so, res.stats);
    else ok = false;
    if (!ok) std::cerr << "warning: could not write all outputs under prefix '" << out << "' (folder missing?)\n";
    printStats(std::cout, res.stats);
    std::cout << "outputs: " << out << ".contigs.fa, " << out << ".variants.tsv, " << out << ".stats.txt\n";
    return 0;
}

int cmdBench(const Args& a) {
    std::vector<size_t> sizes;
    {
        std::stringstream ss(a.str("sizes", "1000,5000,20000,100000"));
        std::string tok;
        while (std::getline(ss, tok, ',')) sizes.push_back((size_t)std::atof(tok.c_str()));
    }
    Params p = paramsFrom(a);
    SimParams sp = simFrom(a);
    std::ofstream csv;
    if (a.has("csv")) csv.open(a.str("csv"));
    std::cout << statsCsvHeader() << "\n";
    if (csv) csv << statsCsvHeader() << "\n";
    for (size_t n : sizes) {
        sp.numReads = n;
        sp.genomeLen = (size_t)((double)n * sp.readLenMean / sp.coverage);
        SimData d = simulate(sp);
        AssemblyResult r = assembleReads(d.reads, p, &d.ref, &d.truth);
        const std::string row = statsCsvRow(r.stats);
        std::cout << row << std::endl;
        if (csv) csv << row << "\n";
    }
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        usage();
        return 2;
    }
    const std::string cmd = argv[1];
    const Args a = parseArgs(argc, argv, 2);
    if (cmd == "simulate") return cmdSimulate(a);
    if (cmd == "assemble") return cmdAssemble(a);
    if (cmd == "bench") return cmdBench(a);
    usage();
    return cmd == "help" || cmd == "--help" ? 0 : 2;
}
