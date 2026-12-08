# dnaasm – DNA genome reconstruction from noisy reads (C++17)

Reconstructs an unknown genome from short, unordered, noisy reads (substitutions, indels,
duplicates, reverse-complement reads, uneven coverage, optional Phred qualities), reports
variants, and prints statistics. Reads are only compared when they share seeds, never all against all.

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
`--min-support` / `--min-frac` (variant allele thresholds, 4 reads / 20 %), `--max-occ` (repeat limit; chosen automatically, at least 100, when not given), `--threads`.

## Algorithm

| Stage | File | What it does |
|---|---|---|
| a. Indexing / candidates | `kmer_indeks` | Canonical minimizers (k, w) in a flat sorted array. A read looks up its minimizers, clusters hits per (read, strand, diagonal) and keeps pairs with ≥ `min-hits` consistent seeds. k-mers occurring > `max-occ` times (repeats) are ignored; the limit rises with coverage. Both strands handled by canonical k-mers. |
| b. Approximate overlap | `overlap` | Banded edit distance (band ≤ 32, early abort at `err`·length) over the region implied by the seed diagonal. Classifies dovetail / containment; rejects poor overlaps. |
| c. Overlap graph | `graph` | Nodes = read orientations, weighted directed edges (score = overlap length × identity), CSR storage. Contained reads and duplicates removed; Myers transitive reduction. |
| d. Reconstruction | `graph`, `assembler` | Greedy best-overlap edge selection (highest score first, each node one successor/predecessor, union-find forbids cycles/repeat reuse), chains become contigs. Ambiguous junctions (second-best edge ≥ 90 % of best) are counted as repeat indicators. |
| e. Error correction | `agreement` | All reads (also contained ones) are mapped back to the draft by seed vote + banded semi-global alignment; quality-weighted column voting fixes substitutions and indels; repeated for `--rounds`. |
| Variants | `agreement`, `mutations` | (1) Contigs vs reference (anchor chain + gap DP) → SNP/INS/DEL; (2) pileup minor alleles supported by ≥ 4 reads **and** ≥ 20 % of coverage (noise is ~1 % per base so it rarely passes) → subpopulation variants. |

Read statistics, reference accuracy, edit distance, TP/FP/FN, per-stage time and peak memory are in `stats.txt`.
Accuracy = `1 − (edit distance + uncovered reference bases) / reference length`.

## Choosing parameters

* **k / w**: a seed must survive the error rate. ~1–2 % errors: k = 16, w = 6 (defaults). ~4 % errors
  (3 % substitutions + 1 % indels): add `-k 11 -w 4`; on a 50 kb test this cut contigs from 59 to 15.
  Larger k = fewer false candidates / smaller index; smaller k = more sensitive.
* **min-overlap** must be below the shortest useful overlap but well above chance matches (50 for 150 bp reads).
* **err** bounds the edit rate of an accepted overlap; set it ≥ 2× the per-read error rate. Without `--err` the program
  samples reads and raises the limit from 0.10 towards 0.15 when they are noisy.
* **min-support / min-frac** trade sensitivity for false positives in minor-allele calls; the 30 % subpopulation
  at low-coverage regions is the usual source of misses.
* Repeats: planted repeats shorter than a read are resolved; longer ones are not resolvable from overlaps alone
  and show up as contig breaks. They can also cause distant regions to be glued together;
  with `--ref` these are counted as "wrong joins".

## Measured results (30× coverage, 150 bp reads ±25, 1 % errors, 1 variant / 1000 bp, no subpopulation)

Single run on a Windows laptop (Intel i3-1115G4, 4 threads), MSVC release build, with the `bench` command above.
No wrong joins at any size.

| reads | genome | candidate pairs | all pairs n(n−1)/2 | contigs | identity | planted found | FP | time | peak mem |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1,000 | 5 kb | 29,711 | 499,500 | 1 | 99.24 % | 4 / 4 | 0 | 0.3 s | 6 MB |
| 5,000 | 25 kb | 135,548 | 12.5 M | 1 | 99.89 % | 23 / 23 | 0 | 1.0 s | 14 MB |
| 20,000 | 100 kb | 519,412 | 200 M | 1 | 99.87 % | 99 / 99 | 0 | 4.0 s | 37 MB |
| 100,000 | 500 kb | 2.6 M | 5.0 G | 2 | 99.87 % | 482 / 482 | 0 | 21 s | 164 MB |
| 300,000 | 1.5 Mb | 7.9 M | 45 G | 3 | 99.88 % | 1423 / 1428 | 12 | 64 s | 483 MB |
| 500,000 | 2.5 Mb | 13.0 M | 125 G | 7 | 99.87 % | 2366 / 2370 | 10 | 110 s | 797 MB |

At fixed coverage, candidate comparisons grow linearly (~26 per read) while all-pairs grows quadratically (0.01 % at
500k reads); time and memory grow roughly linearly. When only the coverage grows, on the same genome, comparisons and
time grow quadratically (100 kb: 4 s at 30×, about 300 s at 240×). Remaining identity loss is mostly the planted variants themselves
(the reconstruction should differ from the reference there). With a 30 % subpopulation (`--het-frac 0.3`, 100 kb)
129 of 141 variants were found, 7 false positives.

## Real sequencing reads

| Organism (genome length) | Reads | Contigs | Genome covered | Accuracy | Wrong joins | Time |
|---|---:|---:|---:|---:|---:|---:|
| PhiX174 (5,386) | 5,000 | 2 | 100 % | 99.72 % | 1 | 0.7 s |
| PhiX174, second run | 2,500 | 1 | 100 % | 99.91 % | 1 | 0.3 s |
| Lambda phage (48,502) | 25,000 | 65 | 87.5 % | 85.9 % | 0 | 2.3 s |
| SARS-CoV-2 (29,903) | 5,000 | 200 | 98.5 % | 67.7 % | 21 | 1.7 s |
| *E. coli* (4,641,652) | 100,000 | 2,856 | 13.2 % | 13.2 % | 42 | 7 s |
| *E. coli* | 250,000 | 9,127 | 72.1 % | 72.0 % | 89 | 27 s |
| *E. coli* | 500,000 | 4,059 | 94.3 % | 94.3 % | 93 | 55 s |

Runs: SRR353669, ERR266411 (sampled evenly, the file is sorted by position), SRR17327637, DRR259114, ERR022075.
All are Illumina reads from the European Nucleotide Archive, compared with NC_001422.1, NC_001416.1,
NC_045512.2 and NC_000913.3. Only the first file of each pair was used.

- **PhiX** is nearly complete. Its genome is a circle and the reference is written as a line, which is the likely
  cause of the one wrong join.
- **Lambda:** this sample lacks 5,996 letters of the reference. Pieces checked from inside that stretch appear in no read, and the program reports the
  deletion. That is why coverage is 87.5 % and accuracy looks low.
- **SARS-CoV-2** does badly. The sample is from monkey tissue, so it probably contains other DNA and RNA, but this
  was not checked.
- ***E. coli*** at 500,000 reads is only about 11 reads deep, so it stays in many pieces.
- Raw reads can still contain sequencing adapters, which the program does not trim.

Limitations: haploid model; fixed differences are found by comparing with a reference (without `--ref` only
minor alleles in the pileup are reported); very noisy data fragments the assembly unless k is lowered.

run: 
cd C:\Users\Administrator\Desktop\dna-assembler
.\build\dnaasm.exe assemble --reads data/sample.reads.fq --ref data/sample.ref.fa --truth data/sample.truth.tsv --out out/sample
