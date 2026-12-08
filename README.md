# dnaasm – DNA genome reconstruction from noisy reads (C++17)

Reconstructs an unknown genome from short, unordered, noisy reads (substitutions, indels,
duplicates, reverse-complement reads, uneven coverage, optional Phred qualities), reports
variants, and prints statistics. No O(n²) read comparison anywhere.

## Build and run

```
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release   # or any generator
cmake --build build
build/dnatests                                             # unit + end-to-end tests

build/dnaasm simulate --out data/sim --genome 100000 --cov 30 --het-frac 0.3
build/dnaasm assemble --reads data/sim.reads.fq --ref data/sim.ref.fa --truth data/sim.truth.tsv --out out/sim
build/dnaasm bench --sizes 1000,5000,20000,100000,300000,500000 --csv out/bench.csv
```

`assemble` writes `<out>.contigs.fa`, `<out>.variants.tsv`, `<out>.stats.txt` (also printed).
`--ref` and `--truth` are optional; they only add evaluation (accuracy, edit distance, TP/FP/FN)
and reference coordinates for variants. `--truth` needs `--ref`. Reads may be FASTA, FASTQ (qualities used
for voting) or one sequence per line. A cut-off or malformed FASTQ file is rejected with a message.
`data/sample.*` is a small ready-made dataset.

Main options: `-k` (k-mer, 8..31, default 16), `-w` (minimizer window, 6), `--min-overlap` (50),
`--err` (max edit rate inside an overlap; chosen automatically between 0.10 and 0.15 when not given), `--min-hits` (2), `--rounds` (consensus rounds, 2),
`--min-support` / `--min-frac` (variant allele thresholds, 4 reads / 20 %), `--max-occ` (100), `--threads`.

## Algorithm

| Stage | File | What it does |
|---|---|---|
| a. Indexing / candidates | `kmer_indeks` | Canonical minimizers (k, w) in a flat sorted array. A read looks up its minimizers, clusters hits per (read, strand, diagonal) and keeps pairs with ≥ `min-hits` consistent seeds. k-mers occurring > `max-occ` times (repeats) are ignored. Both strands handled by canonical k-mers. |
| b. Approximate overlap | `overlap` | Banded edit distance (band ≤ 32, early abort at `err`·length) over the region implied by the seed diagonal. Classifies dovetail / containment; rejects poor overlaps. |
| c. Overlap graph | `graph` | Nodes = read orientations, weighted directed edges (score = overlap length × identity), CSR storage. Contained reads and duplicates removed; Myers transitive reduction. Paths stop at forks, where two continuations disagree. |
| d. Reconstruction | `graph`, `assembler` | Greedy best-overlap edge selection (highest score first, each node one successor/predecessor, union-find forbids cycles/repeat reuse), chains become contigs. Ambiguous junctions (second-best edge ≥ 90 % of best) are counted as repeat indicators. |
| e. Error correction | `agreement` | All reads (also contained ones) are mapped back to the draft by seed vote + banded semi-global alignment; quality-weighted column voting fixes substitutions and indels; repeated for `--rounds`. |
| Variants | `agreement`, `mutations` | (1) Contigs vs reference (anchor chain + gap DP) → SNP/INS/DEL; (2) pileup minor alleles supported by ≥ 4 reads **and** ≥ 20 % of coverage (noise is ~1 % per base so it rarely passes) → subpopulation variants. |

Read statistics, reference accuracy, edit distance, TP/FP/FN, per-stage time and peak memory are in `stats.txt`.
Accuracy = `1 − (edit distance + uncovered reference bases) / reference length`.

## Choosing parameters

* **k / w**: a seed must survive the error rate. ~1–2 % errors: k = 16, w = 6 (defaults). ~4 % errors
  (3 % substitutions + 1 % indels): add `-k 11 -w 4`; on a 50 kb test this cut contigs from about 100 to about 30.
  Larger k = fewer false candidates / smaller index; smaller k = more sensitive.
* **min-overlap** must be below the shortest useful overlap but well above chance matches (50 for 150 bp reads).
* **err** bounds the edit rate of an accepted overlap; set it ≥ 2× the per-read error rate. Without `--err` the program
  samples reads and raises the limit from 0.10 towards 0.15 when they are noisy.
* **min-support / min-frac** trade sensitivity for false positives in minor-allele calls; the 30 % subpopulation
  at low-coverage regions is the usual source of misses.
* Repeats: planted repeats shorter than a read are resolved; longer ones are not resolvable from overlaps alone
  and show up as contig breaks. The program stops a contig at a fork instead of guessing, so repetitive data
  gives more, shorter contigs. Some wrong joins can still happen; with `--ref` they are counted as "wrong joins".

## Measured results (30× coverage, 150 bp reads ±25, 1 % errors, 1 variant / 1000 bp, no subpopulation)

Single run on a Windows laptop (Intel i3-1115G4, 4 threads), MSVC release build, with the `bench` command above.
Measured just before two last small adjustments (stricter fallback links, smaller noise sample), so contig counts
and times may differ slightly. No wrong joins at any size.

| reads | genome | candidate pairs | all pairs n(n−1)/2 | contigs | identity | planted found | FP | time | peak mem |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1,000 | 5 kb | 29,711 | 499,500 | 2 | 99.22 % | 4 / 4 | 0 | 1.2 s | 6 MB |
| 5,000 | 25 kb | 135,548 | 12.5 M | 1 | 99.89 % | 23 / 23 | 0 | 3.4 s | 15 MB |
| 20,000 | 100 kb | 519,412 | 200 M | 3 | 99.87 % | 99 / 99 | 0 | 6.6 s | 41 MB |
| 100,000 | 500 kb | 2.6 M | 5.0 G | 2 | 99.87 % | 482 / 482 | 0 | 21 s | 180 MB |
| 300,000 | 1.5 Mb | 7.9 M | 45 G | 5 | 99.88 % | 1423 / 1428 | 12 | 65 s | 484 MB |
| 500,000 | 2.5 Mb | 13.0 M | 125 G | 12 | 99.87 % | 2366 / 2370 | 11 | 107 s | 794 MB |

Candidate comparisons grow linearly (~26 per read) while all-pairs grows quadratically (0.01 % at 500k reads);
time and memory grow roughly linearly. Remaining identity loss is mostly the planted variants themselves
(the reconstruction should differ from the reference there). With a 30 % subpopulation (`--het-frac 0.3`, 100 kb)
129 of 141 variants were found, 7 false positives.

Limitations: haploid model; fixed differences are found by comparing with a reference (without `--ref` only
minor alleles in the pileup are reported); very noisy data fragments the assembly unless k is lowered.
