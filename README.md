# dnaasm – DNA genome reconstruction from noisy reads (C++17)

Reconstructs an unknown genome from short, unordered, noisy reads (substitutions, indels,
duplicates, reverse-complement reads, uneven coverage, optional Phred qualities), reports
variants, and prints statistics. Reads are only compared when they share seeds, never all against all.

## Build

Needs CMake and a C++17 compiler. Run all commands from the project folder.

```
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release   # or any generator
cmake --build build
build/dnatests                                             # unit + end-to-end tests
```

If Windows reports "An Application Control policy has blocked this file", Smart App Control is blocking
the newly compiled, unsigned program.

## Run with simulated DNA

The program generates its own genome and reads, so nothing has to be downloaded.

```
build/dnaasm simulate --out data/sim --genome 100000 --cov 30 --het-frac 0.3
build/dnaasm assemble --reads data/sim.reads.fq --ref data/sim.ref.fa --truth data/sim.truth.tsv --out out/sim
```

`data/sample.*` is a small ready-made dataset:

```
build/dnaasm assemble --reads data/sample.reads.fq --ref data/sample.ref.fa --truth data/sample.truth.tsv --out out/sample
```

The files in `examples/` are small enough to read by eye. Their reads are only 25–41 letters long, shorter
than the default minimum overlap, so they need these settings (with the defaults they give 0 contigs):

```
build/dnaasm assemble --reads examples/tiny.reads.fq --ref examples/tiny.ref.fa --truth examples/tiny.truth.tsv --out out/tiny --min-overlap 20 -k 11 -w 4 --min-contig 30
build/dnaasm assemble --reads examples/gap.fq --ref examples/gap.ref.fa --out out/gap --min-overlap 20 -k 11 -w 4 --min-contig 30
build/dnaasm assemble --reads examples/repeat.fq --ref examples/repeat.ref.fa --out out/repeat --min-overlap 20 -k 11 -w 4 --min-contig 30
```

`gap` has a stretch without reads and `repeat` has a repeated region; both come out as 2 contigs.
`examples/broken.fq` is deliberately invalid and is rejected with a message.

## Run with real DNA

Example: the virus PhiX174 (5,386 letters).

| What | Where | Save in `data/` as |
|---|---|---|
| Reads | [European Nucleotide Archive, run SRR353669](https://www.ebi.ac.uk/ena/browser/view/SRR353669), file `SRR353669_1.fastq.gz` | `SRR353669_1.fastq.gz` |
| Reference (optional, for grading) | [NCBI NC_001422.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_001422.1), *Send to* → *File* → *FASTA* | `phix.ref.fa` |

The program does not read `.gz` files, and this run has about a million reads. The PowerShell below
downloads both files, unpacks the reads and keeps every 210th one (about 5,000):

```powershell
curl.exe --fail --retry 5 --retry-all-errors -o data\SRR353669_1.fastq.gz "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR353/SRR353669/SRR353669_1.fastq.gz"
curl.exe --fail --retry 5 --retry-all-errors -o data\phix.ref.fa "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_001422.1&rettype=fasta&retmode=text"

$gz = New-Object IO.Compression.GZipStream ([IO.File]::OpenRead("$PWD\data\SRR353669_1.fastq.gz")), ([IO.Compression.CompressionMode]::Decompress)
$reader = New-Object IO.StreamReader $gz
$writer = New-Object IO.StreamWriter "$PWD\data\phix.reads.fq"
$i = 0
while ($null -ne ($name = $reader.ReadLine())) {
    $seq = $reader.ReadLine(); $plus = $reader.ReadLine(); $qual = $reader.ReadLine()
    if ($i % 210 -eq 0 -and $i -lt 1050000) { $writer.Write("$name`n$seq`n$plus`n$qual`n") }
    $i++
}
$reader.Close(); $writer.Close()
```

Then assemble:

```
build/dnaasm assemble --reads data/phix.reads.fq --ref data/phix.ref.fa --out out/phix
```

Git ignores everything in `data/` except `data/sample.*`.

## Input and output

Reads may be FASTA, FASTQ (qualities used for voting) or one sequence per line. A cut-off or malformed
FASTQ file is rejected with a message. `--ref` and `--truth` are optional; they only add evaluation
(accuracy, edit distance, TP/FP/FN) and reference coordinates for variants. `--truth` needs `--ref`.

`assemble` writes:

| File | Content |
|---|---|
| `<out>.contigs.fa` | the reconstructed DNA |
| `<out>.variants.tsv` | detected variants: type (SNP, INS, DEL), position, letters, frequency, read support, source |
| `<out>.stats.txt` | statistics, per-stage time and peak memory (also printed) |

In the variants file, `source = reference` means the contig differs from the reference (positions count
from 0; support and depth are 0 because two sequences were compared), and `source = pileup` means a
minority of the reads disagree with the contig.

## Options

| Option | Default | Meaning |
|---|---|---|
| `-k` | 16 | k-mer length (8–31) |
| `-w` | 6 | minimizer window |
| `--min-overlap` | 50 | shortest accepted overlap |
| `--err` | automatic, 0.10–0.15 | highest edit rate inside an overlap |
| `--min-hits` | 2 | consistent seeds needed to compare two reads |
| `--max-occ` | automatic, at least 100 | k-mers more frequent than this are ignored (repeats) |
| `--rounds` | 2 | consensus rounds |
| `--min-support` / `--min-frac` | 4 / 0.20 | thresholds for a minority variant |
| `--min-contig` | 150 | shorter contigs are dropped |
| `--threads` | all cores | worker threads |

Unknown option names are ignored without a warning.

## Algorithm

| Stage | File | What it does |
|---|---|---|
| a. Indexing / candidates | `kmer_indeks` | Canonical minimizers (k, w) in a flat sorted array. A read looks up its minimizers, clusters hits per (read, strand, diagonal) and keeps pairs with ≥ `min-hits` consistent seeds. k-mers occurring > `max-occ` times (repeats) are ignored; the limit rises with coverage. Both strands handled by canonical k-mers. |
| b. Approximate overlap | `overlap` | Banded edit distance (band ≤ 32, early abort at `err`·length) over the region implied by the seed diagonal. Classifies dovetail / containment; rejects poor overlaps. |
| c. Overlap graph | `graph` | Nodes = read orientations, weighted directed edges (score = overlap length × identity), CSR storage. Contained reads and duplicates removed; Myers transitive reduction. |
| d. Reconstruction | `graph`, `assembler` | Greedy best-overlap edge selection (highest score first, each node one successor/predecessor, union-find forbids cycles/repeat reuse), chains become contigs. Ambiguous junctions (second-best edge ≥ 90 % of best) are counted as repeat indicators. |
| e. Error correction | `agreement` | All reads (also contained ones) are mapped back to the draft by seed vote + banded semi-global alignment; quality-weighted column voting fixes substitutions and indels; repeated for `--rounds`. |
| Variants | `agreement`, `mutations` | (1) Contigs vs reference (anchor chain + gap DP) → SNP/INS/DEL; (2) pileup minor alleles supported by ≥ 4 reads **and** ≥ 20 % of coverage (noise is ~1 % per base so it rarely passes) → subpopulation variants. |

## Complexity analysis

`N` reads, `L` average read length, `T = N·L` letters, `w` minimizer window, `M ≈ 2T/(w+1)` seeds,
`C` candidate pairs, `b` band width, `E` graph edges, `d` average node degree, `G` genome length.

| Stage | Time | Memory |
|---|---|---|
| Load and remove duplicates | O(T) expected | O(T) |
| Minimizers (monotonic deque) | O(T) | O(M) |
| Sort the index | O(M log M) | O(M) |
| Candidate search, per read | O(m log M + H log H), m ≈ 2L/(w+1) seeds, H ≤ m·`max-occ` hits | O(H) |
| Banded alignment of all candidates | O(C·L·b), b ≤ 65 | O(b) per thread |
| Graph construction (CSR) | O(E log d) | O(E) |
| Transitive reduction | O(E·d) | O(nodes) |
| Greedy selection with union-find | O(E log E) | O(E) |
| Contig construction | O(total contig length) plus copying reads | O(G) |
| One consensus round | O(N·(m log M + L·25)) | O(G) |
| Reference comparison | O(G log G) plus DP on the gaps between anchors | O(G) |

Comparing every pair with full dynamic programming costs O(N²·L²). Here:

* **Genome grows, coverage fixed:** each read has a roughly constant number of neighbours, so `C = O(N)`
  and total time is about O(N log N).
* **Genome fixed, coverage grows:** each read has proportionally more true neighbours, so `C = O(N²)`.
  Finding all overlaps cannot avoid this, since that many overlaps exist.

The reconstruction step is a heuristic: the related shortest common superstring problem is NP-hard, and
greedy selection does not guarantee the best layout.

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

## Scalability

```
build/dnaasm bench --sizes 1000,5000,20000,100000,300000,500000 --csv out/bench.csv
```

30× coverage, 150 bp reads ±25, 1 % errors, 1 variant per 1000 bp, no subpopulation. Single run on
Windows (AMD Ryzen 5 5500, 12 threads), GCC 16.2 release build. No wrong joins at any size.

| reads | genome | candidate pairs | all pairs n(n−1)/2 | contigs | identity | planted found | FP | time | peak mem |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1,000 | 5 kb | 29,711 | 499,500 | 1 | 99.24 % | 4 / 4 | 0 | 0.1 s | 9 MB |
| 5,000 | 25 kb | 135,548 | 12.5 M | 1 | 99.89 % | 23 / 23 | 0 | 0.2 s | 18 MB |
| 20,000 | 100 kb | 519,412 | 200 M | 1 | 99.87 % | 99 / 99 | 0 | 0.8 s | 43 MB |
| 100,000 | 500 kb | 2.6 M | 5.0 G | 2 | 99.87 % | 482 / 482 | 0 | 3.9 s | 168 MB |
| 300,000 | 1.5 Mb | 7.9 M | 45 G | 3 | 99.88 % | 1423 / 1428 | 12 | 14 s | 481 MB |
| 500,000 | 2.5 Mb | 13.0 M | 125 G | 7 | 99.87 % | 2366 / 2370 | 10 | 23 s | 800 MB |

At fixed coverage, candidate comparisons grow linearly (~26 per read) while all-pairs grows quadratically (0.01 % at
500k reads); time and memory grow roughly linearly. Remaining identity loss is mostly the planted variants themselves
(the reconstruction should differ from the reference there). With a 30 % subpopulation (`--het-frac 0.3`, 100 kb)
129 of 141 variants were found, 7 false positives.

When only the coverage grows, on the same 100 kb genome, comparisons grow quadratically:

| coverage | reads | candidate pairs | time | peak mem |
|---:|---:|---:|---:|---:|
| 30× | 20,000 | 0.5 M | 0.7 s | 43 MB |
| 60× | 40,000 | 2.1 M | 2.0 s | 84 MB |
| 120× | 80,000 | 8.4 M | 6.8 s | 217 MB |
| 240× | 160,000 | 33.5 M | 25 s | 669 MB |

These rows come from `build/dnaasm bench --sizes <reads> --cov <coverage>`.

## Real sequencing reads

| Organism (genome length) | Reads | Contigs | Genome covered | Accuracy | Wrong joins | Time |
|---|---:|---:|---:|---:|---:|---:|
| PhiX174 (5,386) | 5,000 | 1 | 100 % | 99.89 % | 1 | 0.2 s |
| PhiX174, second run | 2,500 | 1 | 100 % | 99.91 % | 1 | 0.1 s |
| Lambda phage (48,502) | 25,000 | 65 | 87.5 % | 85.9 % | 0 | 0.5 s |
| SARS-CoV-2 (29,903) | 5,000 | 197 | 98.5 % | 67.9 % | 21 | 0.4 s |
| *E. coli* (4,641,652) | 100,000 | 2,856 | 13.2 % | 13.2 % | 42 | 2.6 s |
| *E. coli* | 250,000 | 9,127 | 72.1 % | 72.0 % | 89 | 12 s |
| *E. coli* | 500,000 | 4,059 | 94.3 % | 94.3 % | 93 | 20 s |

Runs, in table order: SRR353669 (sampled as above), ERR266411 (every 290th read, the file is sorted by
position), SRR17327637, DRR259114 and ERR022075 (the first reads of each file). All are Illumina reads from
the European Nucleotide Archive, compared with NC_001422.1, NC_001416.1, NC_045512.2 and NC_000913.3. Only
the first file of each pair was used. Same computer and build as the scalability tables.

- **PhiX** is nearly complete. Its genome is a circle and the reference is written as a line, which is the likely
  cause of the one wrong join.
- **Lambda:** this sample lacks 5,996 letters of the reference. Pieces checked from inside that stretch appear in no read, and the program reports the
  deletion. That is why coverage is 87.5 % and accuracy looks low.
- **SARS-CoV-2** does badly. The sample is from monkey tissue, so it probably contains other DNA and RNA, but this
  was not checked.
- ***E. coli*** at 500,000 reads is only about 11 reads deep, so it stays in many pieces.
- Raw reads can still contain sequencing adapters, which the program does not trim.

## Limitations

* Haploid model: one consensus sequence is produced.
* Fixed differences are found by comparing with a reference; without `--ref` only minor alleles in the pileup are reported.
* Very noisy data fragments the assembly unless k is lowered, and gives more false positives.
* Repeats longer than a read are detected (ambiguous junctions, wrong joins) but not resolved.
* Accuracy does not penalise sequence that was assembled twice.
