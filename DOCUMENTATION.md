# dnaasm – Detailed Project Documentation

This document explains every part of the project: the problem, the overall design, each source file,
each algorithm (with the reasoning behind it), the data formats, the evaluation methodology, the tests,
and the known limitations. The short usage guide and measured results are in `README.md`.

---

## 1. Problem and goals

**Input:** a large set of short DNA *reads* that come from one unknown genome. The reads are
unordered, have different lengths, may come from either DNA strand (forward or reverse-complement),
contain sequencing errors (substitutions, insertions, deletions), include duplicates, and cover
different regions with different depth. Optionally each base has a Phred quality score.

**Output:**
1. The reconstructed sequence (one or more contigs).
2. A list of detected mutations / variations.
3. Statistics: reads used, overlaps found, average overlap quality, reconstruction length, time, memory,
   candidate comparisons, plus accuracy metrics when a reference is known.

**Central challenge:** comparing every pair of reads costs O(n²). With 500,000 reads that is
125 billion pairs. The program must avoid this and still stay accurate in the presence of noise,
repeats and uneven coverage.

**Approach in one paragraph:** index small "seed" substrings of all reads so that only reads sharing seeds
are ever compared (candidate generation); verify each candidate with a banded edit-distance alignment
(approximate overlap); build a graph whose nodes are reads and whose edges are overlaps; simplify it and
walk it into contigs (a layout); map all reads back onto the layout and vote column by column to fix errors
(consensus); finally compare with a reference and inspect the read pileup to report variants.

---

## 2. Repository layout

```
dna-assembler/
├── include/            public headers (one per module)
│   ├── utils.h         parameters, reads, FASTA/FASTQ I/O, RNG, timers, threads (header-only)
│   ├── kmer_indeks.h   minimizers + k-mer index + candidate query
│   ├── overlap.h       banded edit distance + overlap classification
│   ├── graph.h         overlap graph, transitive reduction, greedy edge selection
│   ├── assembler.h     end-to-end pipeline entry point
│   ├── agreement.h     read mapping, pileup, consensus, minor-allele variant calling
│   ├── mutations.h     Variant type, reference alignment, truth I/O, scoring
│   ├── stats.h         statistics struct and reporting
│   └── simulator.h     synthetic data generator
├── src/                implementations (+ main.cpp, the CLI)
├── tests/test_main.cpp assert-style unit and end-to-end tests
├── data/sample.*       small ready-made dataset (reads, reference, truth)
├── examples/           tiny datasets used by EXAMPLE.md
├── CMakeLists.txt      build (static library `dnacore`, executables `dnaasm`, `dnatests`)
├── README.md           usage + measured results
├── DOCUMENTATION.md    this file
├── EXPLAINED.md        beginner's guide, including the list of fixed bugs
├── EXAMPLE.md          worked example, start to finish
└── CHAT.md             saved question-and-answer session
```

The source files contain no comments; this document is the reference for what each part does. They use
`using namespace std;` (inside `namespace dna` in headers).

Everything lives in the namespace `dna`. The library (`dnacore`) contains all modules except `main.cpp`;
both `dnaasm` (the CLI) and `dnatests` link against it. Windows builds link `psapi` for memory measurement,
and all builds link `Threads`.

### Pipeline data flow

```
reads ─► dedupe ─► KmerIndex ─► per-read candidates ─► banded overlap alignment
                                                          │
                       contained reads flagged ◄──────────┤  dovetail overlaps stored
                                                          ▼
                              OverlapGraph (CSR) ─► transitive reduction ─► greedy edge selection
                                                          ▼
                                          chains of reads ─► draft contigs
                                                          ▼
                       polishRound × N  (map reads, pileup, vote, rebuild contig)
                                                          ▼
              orient to reference ─► variantPass (final mapping + pileup variants)
                                                          ▼
                 contig-vs-reference alignment ─► variants, edit distance ─► scoring vs truth ─► Stats
```

---

## 3. Core concepts used throughout

* **Read orientation / nodes.** A read can appear as itself (forward, strand 0) or as its reverse
  complement (strand 1). The graph therefore has two nodes per read: node `2*i` = forward, `2*i+1` =
  reverse complement. `node ^ 1` flips the strand ("twin" node).
* **Overlap (dovetail).** The *suffix* of read A matches the *prefix* of read B. A *containment* means
  one read lies entirely inside another.
* **Diagonal.** For reads A and B (B already oriented to match A), `d` = position in A where B starts.
  `d ≥ 0`: B starts inside A. `d < 0`: B starts before A. All seeds shared by the same true overlap
  agree (approximately) on `d`; random matches don't.
* **Offset of an edge.** For an edge `u → v`, the offset is the start of `v` relative to the start of `u`.
  The overlap length is `len(u) − offset`.
* **Twin edge.** Every overlap is stored twice: `u → v` and the reverse-complement view `v^1 → u^1`
  with offset `d + len(v) − len(u)`. This keeps the graph strand-symmetric.
* **Coordinates for variants (0-based).** SNP replaces base `pos`. DEL removes `ref[pos, pos+len)`.
  INS inserts `alt` *before* base `pos`.

---

## 4. Module reference

### 4.1 `utils.h` – shared helpers

* **`Params`** – every tunable parameter with defaults:

  | Field | Default | Meaning |
  |---|---:|---|
  | `k` | 16 | k-mer length (8–31) |
  | `w` | 6 | minimizer window (number of consecutive k-mers) |
  | `minOverlap` | 50 | minimum overlap length in bases |
  | `maxErr` | 0.10 | maximum edit rate inside an accepted overlap (lower bound when adapting) |
  | `adaptErr` | true | choose the overlap error limit from the data; off when `--err` is given |
  | `adaptErrLimit` | 0.15 | highest limit the adaptation may choose |
  | `forkRatio` | 0.80 | an edge scoring at least this × the best one is a real rival (see §4.4) |
  | `minHits` | 2 | minimum shared minimizers on one diagonal |
  | `maxOcc` | 100 | k-mers occurring more often than this are skipped (repeats) |
  | `clusterGap` | 8 | diagonals closer than this are merged into one seed cluster |
  | `fuzz` | 10 | tolerance when deciding an edge is transitive |
  | `ambiguity` | 0.90 | second-best edge ≥ this × best ⇒ "ambiguous junction" |
  | `minContigReads` | 3 | chains with fewer reads are discarded |
  | `minContigLen` | 150 | final contigs shorter than this are discarded |
  | `polishRounds` | 2 | consensus rounds |
  | `mapBand` | 12 | band half-width when mapping reads to contigs |
  | `mapErr` | 0.20 | maximum edit rate to accept a read mapping |
  | `minVarSupport` | 4 | reads needed to support a pileup variant |
  | `minVarFrac` | 0.20 | fraction of coverage needed for a pileup variant |
  | `threads` | 0 | 0 = all hardware threads |

* **`Read`** – `name`, `seq` (upper-case ACGT), `qual` (Phred+33 string, empty if unknown).
* **Base helpers** – `baseCode` (A/C/G/T → 0–3), `baseChar`, `complementBase`, `revcomp`, `revcompInto`
  (reuses a buffer, avoids allocation in hot loops), `normalizeRead` (any non-ACGT base becomes `A` with
  the lowest quality so the pipeline only ever sees four letters).
* **`loadReads`** – auto-detects the format from the first character: `>` FASTA (multi-line sequences
  allowed), `@` FASTQ (4-line records; the `+` line and quality length are validated, and a file ending inside a
  record is an error), otherwise one sequence per line. A leading UTF-8 byte-order mark and trailing spaces or
  tabs are ignored.
  `writeFasta` (80-column lines) and `writeFastq` (fills `I` when qualities are missing).
* **`baseWeight(qual, i)`** – Phred score of base *i* clamped to 1..40, or 10 when no qualities exist.
  Used as the vote weight in consensus.
* **`Rng`** – small deterministic generator (splitmix64) with `uniform`, `below`, `normal`;
  makes simulations reproducible via `--seed`. `mix64` is also the hash function used for k-mers.
* **`Timer`, `nowSec`, `peakMemoryBytes`** – wall-clock timing; peak working set via
  `GetProcessMemoryInfo` on Windows or `VmHWM` from `/proc/self/status` elsewhere.
* **`parallelFor(n, threads, f, chunk)`** – runs `f(begin, end, threadId)` over `[0,n)` with dynamic chunk
  scheduling from an atomic counter. This is the only parallel primitive; all per-thread scratch data is
  indexed by `threadId`.

### 4.2 `kmer_indeks` – indexing and candidate generation

**Why minimizers.** Indexing every k-mer of every read would be large and would produce many redundant
hits. A *minimizer* scheme keeps, for each window of `w` consecutive k-mers, only the one with the smallest
hash. Two reads sharing a long exact stretch are guaranteed to pick the same minimizer inside it, so
overlapping reads still share seeds, while the index is about `2/(w+1)` of the full size (≈ 28 % with w = 6).

**`computeMinimizers(s, k, w, out)`**
1. Rolls a 2-bit forward k-mer and its reverse-complement k-mer simultaneously.
2. Uses the *canonical* k-mer (the smaller of the two) and hashes it with `mix64`. The `strand` flag records
   which one was canonical. Because of this, a read and its reverse complement produce the same hashes,
   so strands need no special treatment during lookup.
3. Palindromic k-mers (forward == reverse complement) are ignored since their strand is undefined.
4. A monotone deque yields the window minimum in O(1) amortised; consecutive duplicates are emitted once.

**`KmerIndex::build`** – in parallel, computes minimizers of all sequences into per-thread buffers, concatenates
them into one flat `std::vector<Seed>` (`hash`, `target` id, `pos<<1|strand`; 16 bytes each) and sorts by
hash. A flat sorted array is far smaller and more cache-friendly than a hash map of vectors; lookups use
binary search. It also stores sequence lengths (needed to compute the diagonal for opposite-strand hits).

**`KmerIndex::query(q, minTarget, ...)`** – the candidate generator.
1. Compute the query's minimizers.
2. For each minimizer find all index entries with the same hash. If there are more than `maxOcc`, the k-mer
   is considered repetitive and skipped (this also bounds the work per query).
3. For each entry whose target id is `> minTarget` (so a pair is examined once, from the lower id) compute the
   *diagonal*. Same strand: `d = posQuery − posTarget`. Opposite strand: the target is conceptually
   reverse-complemented, so `d = posQuery − (lenTarget − k − posTarget)`. Record `(target, rc, d)`.
4. Sort by `(target, rc, d)`; within a target/strand, consecutive diagonals less than `clusterGap` apart form a
   cluster. Indels shift the diagonal slightly along an overlap, which is why a tolerance is used rather than
   exact equality.
5. For each target keep the cluster with the most hits; emit it as a `Hit` if it has at least `minHits` seeds.
   `Hit.diag` is the median diagonal of the cluster; `Hit.rc` says whether the target must be
   reverse-complemented.

The same function is reused later to map reads onto contigs (with `minTarget = -1`).

**Complexity.** Index build is O(N log N) in the number of seeds. A query costs O(m · (log N + occurrences))
for `m` minimizers; with a coverage of C, each read has O(C) true neighbours, so total work is
O(n · C) rather than O(n²).

### 4.3 `overlap` – approximate overlap detection

**`bandedEditDistance(a, la, b, lb, band, maxEd)`** – classic Levenshtein DP restricted to cells with
`|i − j| ≤ band`, using two rolling rows of width `2·band+1`. Cells outside the band are infinite. It stops
early and returns `maxEd + 1` as soon as the best value in a row exceeds `maxEd` (no completion can get
better because DP values never decrease along a path). Cost O(L · band) instead of O(L²).

**`alignOverlap(A, Bp, d, params)`**
1. From `d` determine the overlapping region: `aStart = max(0,d)`, `bStart = max(0,−d)`,
   `L = min(lenA − aStart, lenB − bStart)`. Reject if `L < minOverlap`.
2. `maxEd = floor(maxErr · L)`; band = `min(maxEd + 1, 32)`.
3. Run the banded alignment of the two equal-length slices. Reject if the distance exceeds `maxEd`.
4. Classify:
   * `d ≥ 0`: B inside A if `d + lenB ≤ lenA` (→ `BContainedInA`) else a dovetail A→B.
   * `d < 0`: A inside B if `d + lenB ≥ lenA` (→ `AContainedInB`) else a dovetail B→A.
   * `d = 0` with B longer than A: both start together, so A is inside B (→ `AContainedInB`).
5. Result holds `len`, `ed`, `identity = 1 − ed/len`.

Because the slices are aligned globally, an indel near the end of the overlap can cost slightly more than its
true edit count (a gap plus an end mismatch). That is a deliberately cheap approximation; the thresholds are
loose enough that real overlaps still pass, and consensus later corrects the exact layout.

`OverlapRec {a, b, d, identity, rc}` is the compact record kept for every accepted dovetail overlap. Containments
are *not* stored as edges – they only set a "contained" flag on the smaller read.

### 4.4 `graph` – the overlap graph

**Construction (`build`)**
* Skips overlaps involving contained reads (a contained read adds no new sequence; keeping it would only add
  redundant edges). Contained reads are still used later for consensus.
* For each overlap creates `u → v` and its twin (see §3). Edge score = `(len(u) − offset) · identity`
  (longer and cleaner overlaps score higher).
* Stored as **CSR** (compressed sparse row): an `offsets_` array plus one contiguous `edges_` array,
  sorted by offset within each node. This avoids per-node vectors and keeps memory small for millions of edges.

**Transitive reduction (`reduceTransitive`, Myers-style)**
If `u → v` and `v → w` exist and `u → w` has (almost) the offset of the two combined
(`|d(u,v) + d(v,w) − d(u,w)| ≤ fuzz`), then `u → w` is implied by the path through `v` and is marked dropped.
This removes the many long-range edges that exist at high coverage, typically cutting the edge count by
~6× (e.g. 62,508 → 10,118 on the 100 kb test). It only ever removes edges with a larger offset than an
alternative, so the best (nearest) neighbour is never dropped.

**Ambiguity count.** For each node the best and second-best surviving edge scores are compared; if
`second ≥ ambiguity · best` the node is counted as an ambiguous junction. The number is only reported.

**Forks (`isFork`).** A node is a fork when two of its surviving successors both score at least
`forkRatio` × the best and have no overlap with each other, so they continue into different DNA. The layout
stops there instead of guessing. This is the usual picture at the edge of a repeat longer than a read.

**Greedy edge selection** (`selectBestOverlaps`)
1. Collect all non-dropped edges, sort by score (descending; ties by smaller offset, then index).
2. Accept an edge `u → v` only if `u` has no successor yet, `v` has no predecessor yet, and `u`'s and `v`'s
   reads are not already connected (**union-find** over reads). The union-find prevents cycles and prevents the
   same read from being used twice in different places. An edge is also refused if either end is a fork, or if
   it scores below `forkRatio` × the best edge of either end (otherwise a blocked best edge would be replaced by a
   weaker, often wrong, one).
3. When accepting, also set the twin link `v^1 → u^1` so the structure stays strand-symmetric.

An earlier version used *mutual best* (both nodes must pick each other); it fragmented the 100 kb test into 47
contigs. Greedy selection with fork stopping gives 3 on the same kind of data. Without fork stopping it gave 1,
but on repetitive genomes it glued distant regions together (10 wrong joins in a test with 300 bp repeats,
2 with fork stopping).
`next(u)` gives the successor, `prev(v)` is derived from the twin, and `nextOffset(u)` the offset used to
splice sequences.

### 4.5 `assembler` – the pipeline

`assembleReads(reads, params, ref, truth)` runs everything and fills `AssemblyResult`
(`contigs`, `variants`, `stats`). It *moves* the unique reads out of the input vector to avoid doubling memory.

1. **Deduplication.** Each read and its reverse complement are hashed (64-bit FNV + `mix64`); the smaller hash is
   the identity of the read. Reads with an already-seen hash are dropped and counted
   (`duplicatesRemoved`); the surviving read stores a *weight* = 1 + number of duplicates, so duplicates still
   count as "incorporated" when their representative is mapped. (A 64-bit collision is theoretically possible
   but astronomically unlikely.)
2. **Index** all unique reads (`KmerIndex::build`). Unless `--err` is given, `overlapErrorLimit` then aligns the
   candidates of about 200 sampled reads and sets the limit to 4 × the median difference, kept between 0.10 and 0.15.
3. **Overlaps (parallel).** For every read, query the index; for every hit align the pair
   (`alignOverlap`, reverse-complementing the target into a thread-local buffer when `rc`). Accepted overlaps
   update statistics; a `BContainedInA`/`AContainedInB` result sets the atomic "contained" flag of the smaller
   read; a dovetail is appended to the thread's `OverlapRec` list. Lists are merged and sorted by read pair, so the
   result does not depend on the number of threads.
   `candidatePairs` counts how many pairs were actually aligned (the key efficiency metric).
4. **Graph**: build, transitive reduction, greedy selection; edge counts are recorded.
5. **Layout.** For each not-yet-used, non-contained read: walk *backwards* with `prev` to the start of its
   chain (stopping at already-used reads or cycles using a stamp array), then walk *forwards* with `next`,
   marking reads as used. Chains with fewer than `minContigReads` reads are discarded. The draft sequence is
   the first read plus, for each next read, the part beyond its overlap with the previous read
   (`overlap = len(prev) − offset`).
6. **Consensus.** `polishRound` is run `polishRounds` times (§4.6); contigs shorter than `k+1` after a round are
   dropped. Finally contigs shorter than `minContigLen` are removed and the rest are sorted longest first.
7. **Variants and evaluation.**
   * If a reference is given, every contig is oriented to it (`ReferenceIndex::orientation`) and reverse-
     complemented if needed, so contig coordinates and pileup variants refer to the same orientation.
   * `variantPass` maps all reads one last time and reports minor alleles; its `mapped` flags give the number of
     *incorporated reads* (weights included).
   * Each contig is aligned to the reference (§4.7); the differences become `source="reference"` variants, and
     the coordinate map (`cmap`) converts pileup variants to reference coordinates.
   * Edit distance, reference coverage (union of aligned intervals) and identity are computed; variants are
     scored against the truth file if provided.
8. **Statistics** (N50, total length, per-stage times, peak memory) are finalised.

### 4.6 `agreement` – consensus, error correction and pileup variants

The first layout is noisy: each stretch of the draft comes from a single read, so it carries that read's
errors, and indels in overlaps can misplace bases by a position. Consensus uses *all* reads to vote.

**`alignToContig(q, C, x, band, maxCost, ops, startCol, cost)`** – banded *semi-global* alignment of a whole
read `q` against contig `C` near expected start column `x`:
* The read must be fully aligned; the contig start/end are free (the read may sit anywhere inside the band).
* DP cells are indexed by (row = read position, band offset = contig column − (x + row) + band), so memory is
  `L × (2·band+1)` bytes of traceback instead of `L × |C|`.
* Moves: diagonal (match/mismatch), `I` (extra read base), `D` (contig base skipped). Ties prefer diagonal, then
  `I`, then `D`, applied consistently, so equivalent indel positions are placed the same way for every read.
  This matters: otherwise one real insertion would be spread over several columns and look like noise.
* Fails (returns false) if the best cost exceeds `maxCost` (= `mapErr · readLength`).

**Mapping (`mapAndPileup`)** – builds a `KmerIndex` over the contigs, then for each read (parallel):
query the index, take the cluster with most seeds, derive the read's expected start `x`
(for a reverse-strand hit the read is reverse-complemented, its qualities reversed, and
`x = lenContig − L + diag`), run `alignToContig`, and apply the alignment to the pileup.

**Pileup.** For each contig column: counts and quality weights for `A, C, G, T` and *deletion*
(5 symbols), stored as arrays of `std::atomic<uint32_t>` so threads can add concurrently without locks.
Insertions are rarer, so they are kept in a mutex-protected sorted map keyed by (contig, column, inserted
string) → (read count, weight).

**`polishRound`** – rebuilds each contig:
* For each column choose the symbol with the highest *quality-weighted* vote (the existing base wins ties).
  A deletion winning the vote removes the column; a column without coverage keeps its draft base.
* After the column, append the best-supported insertion if it is supported by more than half of the coverage
  and at least 2 reads.
* Trim the contig ends while coverage is below 2 reads (ends covered by a single read are unreliable).
* Two rounds are the default because the second mapping uses the corrected draft and places reads more precisely.

**`variantPass`** – maps once more against the *final* contigs (so coordinates are exact) and reports:
* **SNP** where a non-consensus base has ≥ `minVarSupport` reads **and** ≥ `minVarFrac` of the column's reads.
* **DEL** the same way for the deletion symbol; adjacent deleted columns are merged into one multi-base deletion.
* **INS** for stored insertion strings meeting the same thresholds (`cpos = column + 1`). Insertions within
  `mapBand` (12) bases of either contig end are not reported: reads running past the end look like insertions there.
Sequencing noise is ≈ 1 % per base and mostly low quality, so a *different* allele at ≥ 20 % frequency with ≥ 4
reads is very unlikely to be an error; this is how errors are told apart from true variation (e.g. a
subpopulation). It also returns, per read, whether it mapped.

### 4.7 `mutations` – variants, reference comparison and scoring

* **`Variant`** – `type` (SNP/INS/DEL), `pos` (reference coordinate), `ref`, `alt`, `freq`, `support`, `depth`,
  `contig`, `cpos`, `source` (`reference` or `pileup`).
* **I/O** – truth files are TSV `#type pos ref alt freq` (`-` means empty). The report (`variants.tsv`) has
  `type ref_pos contig contig_pos ref alt freq support depth source`.
* **`ReferenceIndex`**
  * Stores all *unique* 24-mers of the reference (sorted) – unique k-mers are unambiguous anchors.
  * `orientation(contig)` counts anchor matches for the contig and for its reverse complement and returns
    +1 / −1 / 0.
  * `align(contig)` first splits the contig where its anchors jump: anchors from both strands are grouped into
    segments whose diagonal changes by at most 100. Each further segment counts as one **wrong join**, the cut is
    placed where the mismatches are fewest, and each part is aligned on its own (`alignBlock`, using only anchors
    near that segment's diagonal). So a wrong join is not reported as a huge deletion; a real indel longer than
    100 bp is counted as a wrong join too. Each part is aligned like this:
    1. Collect all `(contigPos, refPos)` anchor matches.
    2. Keep the longest chain with strictly increasing reference position (LIS in O(n log n)); this discards
       accidental matches.
    3. Select non-overlapping anchors from the chain; stretches between anchors are exact matches.
    4. Align each gap between consecutive anchors with a full global edit-distance DP (they are small,
       typically tens of bases) and read the variants off the traceback: mismatch → SNP, run of `I` → INS,
       run of `D` → DEL. Two indels separated by up to 2 matching bases are merged only if a single indel
       gives exactly the same sequence; otherwise both are reported.
    5. Flanks before the first and after the last anchor (up to 1000 bp) are aligned the same way, except that
       the outer end of the reference is free (up to 32 extra reference bases are offered and unused ones cost
       nothing). Without this, one indel near a contig end was reported together with a second, false one.
    6. Gaps whose DP would exceed 16 million cells are not aligned in detail (counted as edit distance,
       no variants), which protects memory.
    7. Produces `cmap` (contig position → reference position), edit distance, aligned/unaligned counts and the
       covered reference interval.
* **`evaluateVariants(detected, truth, ref, indelTol = 5)`** – a detected variant is a true positive if
  there is an unmatched truth variant of the same type (SNP: same position and alt base; INS/DEL: position within
  ±5, and applying either one to the reference gives the same sequence – indel placement is inherently ambiguous
  in repeats/homopolymers). Each truth
  entry can be matched once; a second detection of an already-matched truth variant is ignored (neither TP nor
  FP). Unmatched detections are false positives, unmatched truth entries false negatives.

### 4.8 `stats` – metrics

`Stats` collects: reads (total / unique / duplicates / contained / in layout / incorporated); seeds; candidate
pairs, naive pair count `n(n−1)/2`, accepted overlaps, average overlap identity and length; graph edges before
and after reduction, number of links, ambiguous junctions; contigs, total length, largest contig, N50; time per
stage and total, peak memory (MB); with a reference: reference length, covered bases, edit distance, identity;
with truth: planted/reported variants, TP, FP, FN.

Definitions:
* *Reads incorporated* – reads (counting folded duplicates) that mapped to the final contigs.
* *Edit distance* – edit distance of the aligned parts plus reference bases not covered by any contig.
* *Accuracy (identity)* – `1 − editDistance / referenceLength`. Note that the planted variants are real
  differences from the reference, so even a perfect reconstruction has identity slightly below 100 %
  (e.g. 100 variants over 100 kb ≈ 99.9 %).
* *Wrong joins* – places where a contig jumps to an unrelated part of the reference (§4.7).
* `printStats` prints the human-readable report; `statsCsvHeader/Row` give one CSV line for benchmarks.

### 4.9 `simulator` – synthetic test data

`simulate(SimParams)` produces a reference, noisy reads and the exact truth, so the assembler can be scored.
1. **Reference** – random bases; `repeats` segments of `repeatLen` bases are copied elsewhere (planted repeats).
2. **Variant sites** – `mutRate × length` positions, at least 60 bp apart and away from the ends; 70 % SNP,
   15 % insertion (1–3 bases), 15 % deletion (1–3 bases). Reads are drawn from the *sample genome* = reference
   plus these mutations, so the true answer differs from the reference exactly at the truth list. With
   `hetFrac > 0`, extra sites are carried only by a subpopulation haplotype that supplies that fraction of the
   reads (truth `freq = hetFrac`), which exercises pileup-based minor-allele detection.
3. **Coverage** – the genome is divided into 2 kb blocks with random weights 0.4–1.6 (uneven coverage; disable
   with `--even`).
4. **Reads** – length ~ Normal(mean, sd), clipped to a minimum; each base is deleted, preceded by an inserted
   base, or substituted with the configured probabilities. Quality scores: correct bases ≈ Q34, erroneous bases
   mostly low (Q8–17, 70 %) and sometimes high (Q25–34), so qualities are informative but not perfect.
   50 % of reads are reverse-complemented; with probability `dupRate` a read is followed by an exact duplicate
   (possibly reverse-complemented).
5. `writeSimData` writes `<prefix>.reads.fq` (or `.fa` with `--no-qual`), `<prefix>.ref.fa`, `<prefix>.truth.tsv`.

### 4.10 `main.cpp` – command-line interface

* `dnaasm simulate --out PREFIX --genome N [--cov C | --reads N] [--read-len L] [--read-sd S] [--sub] [--ins]
  [--del] [--mut-rate] [--het-frac] [--dup] [--repeats] [--repeat-len] [--even] [--no-qual] [--seed]`
* `dnaasm assemble --reads FILE [--ref FILE] [--truth FILE] --out PREFIX [-k] [-w] [--min-overlap] [--err]
  [--min-hits] [--max-occ] [--threads] [--rounds] [--min-support] [--min-frac] [--min-contig]`
  Writes `<out>.contigs.fa`, `<out>.variants.tsv`, `<out>.stats.txt` and prints the statistics. The output
  folder is created if needed; the exit code is 1 if an output cannot be written. Settings that cannot work
  are rejected with a message and exit code 2: for example `-w 0`, a genome under 500 bp, a value that is not a
  number, `--threads` outside 0–1024, error rates adding up to more than 0.5, or `--truth` without `--ref`.
  Unknown option names are ignored, so check spelling.
* `dnaasm bench --sizes 1000,5000,... [--cov] [--read-len] [--csv FILE]` – for each read count simulates a
  genome of `reads × readLen / cov` bases entirely in memory, assembles it, and prints/writes one CSV row. This is the
  scalability experiment.

---

## 5. Why each design choice (summary)

| Requirement / challenge | Choice | Reason |
|---|---|---|
| Avoid O(n²) | minimizer index + seed clustering | only reads sharing seeds are compared; ~26 comparisons per read |
| Noise-tolerant overlaps | banded edit distance with early exit | handles substitutions and indels at O(L·band) |
| Both strands | canonical k-mers, twin nodes/edges | one index, symmetric graph |
| Large graphs | CSR arrays, transitive reduction, contained-read removal | low memory, ~6× fewer edges |
| Layout | greedy by score + union-find | robust to one bad edge, no cycles, no repeated reads |
| Errors vs mutations | quality-weighted pileup voting; variant only if ≥ 4 reads and ≥ 20 % | noise is rare and low quality, variants are consistent |
| Repeats | skip over-frequent k-mers; count ambiguous junctions | cap work; make unresolved spots visible |
| Uneven coverage | per-read candidates, trimming only at < 2 reads | works at 12× in tests |
| Practical at 100k–500k reads | threads, flat arrays, streaming candidates | about 100 s / 0.8 GB for 500k reads on a 4-thread laptop |

---

## 6. Tests (`tests/test_main.cpp`)

Run `build/dnatests`. Checks:
1. `revcomp` correctness and involution.
2. `bandedEditDistance` on identical, substituted, indel and over-threshold inputs.
3. Minimizers of a sequence and of its reverse complement have identical hash sets (strand symmetry).
4. `alignOverlap`: exact dovetail (length 80), containment, one mismatch (edit distance 1), unrelated reads rejected.
5. The index finds the true (reverse-strand) overlap and not the unrelated read, with the right diagonal.
6. `alignToContig` aligns a read with a deletion at the right start with cost 1.
7. Over 2,000 random indel cases, applying the reported variants to the reference rebuilds the contig exactly.
8. Variant scoring rejects an indel of the right length but wrong content, and accepts an equivalent placement.
9. Over 2,000 indels near a contig end, the report never needs more edits than the true change.
10. Reads running past either contig end produce no variant.
11. A 2-base deletion next to a SNP is reported as one deletion.
12. A read starting together with a longer read counts as contained.
13. Input loading: byte-order mark, trailing whitespace, cut-off FASTQ and missing `+` line.
14. A contig glued from two distant regions (either strand, or with a short tail) is counted as a wrong join.
15. A genome with many 300 bp repeats gives at most one wrong join.
16. 1 and 4 threads give identical contigs.
17. End-to-end on a simulated 30 kb genome: at least one contig, identity > 98 %, > 90 % of reads incorporated,
   ≥ 70 % of planted variants found, candidate pairs < 5 % of all pairs.

---

## 7. Choosing parameters

* **k and w** – seeds must survive the error rate. With ~1–2 % errors the defaults (k = 16, w = 6) work. With
  ~4 % errors add `-k 11 -w 4` (the error limit adjusts itself). Smaller k finds more (and more false) candidates; larger k is
  faster and more specific. Genomes with many repeats favour larger k and a lower `--max-occ`.
* **`--min-overlap`** – below this overlaps are not trusted; must be far above chance matches and below the
  typical read length (50 for 150 bp reads).
* **`--err`** – edit rate allowed in an overlap; roughly twice the per-read error rate. Chosen automatically when
  not given.
* **`--min-support` / `--min-frac`** – lower for sensitivity to low-frequency variants, higher to reduce false
  positives (needs deeper coverage for reliable calls).
* **`--rounds`** – 2 is enough in tests; more rounds help only marginally.

### Settings experiment (accuracy against time and memory)

100 kb simulated genome, 20,000 reads. "Clean" has 1 % errors, "noisy" has 4 %. All 99 planted variants exist in
both. Run times varied a lot between identical runs on the test laptop, so read them as rough. Measured just
before two last small adjustments to link selection and the error sample.

| Setting | Clean: contigs / accuracy / found / false / s / MB | Noisy: contigs / accuracy / found / false / s / MB |
|---|---|---|
| defaults (k 16, w 6, min-overlap 50) | 3 / 99.87 % / 99 / 0 / 5.6 / 41 | 201 / 99.55 % / 99 / 162 / 9.5 / 38 |
| `-k 12` | 3 / 99.87 % / 99 / 0 / 5.7 / 42 | 62 / 99.81 % / 99 / 63 / 9.4 / 37 |
| `-k 20` | 5 / 99.87 % / 99 / 0 / 9.7 / 41 | 463 / 98.02 % / 97 / 306 / 6.6 / 38 |
| `-k 24` | 11 / 99.87 % / 99 / 0 / 12.1 / 39 | 560 / 94.45 % / 96 / 425 / 5.6 / 38 |
| `-w 3` | 3 / 99.87 % / 99 / 0 / 13.9 / 51 | 101 / 99.78 % / 99 / 75 / 9.3 / 47 |
| `-w 12` | 4 / 99.87 % / 99 / 0 / 10.6 / 34 | 428 / 98.67 % / 99 / 310 / 7.0 / 33 |
| `--min-overlap 35` | 3 / 99.87 % / 99 / 0 / 8.4 / 42 | 201 / 99.55 % / 99 / 162 / 8.5 / 38 |
| `--min-overlap 80` | 5 / 99.87 % / 99 / 0 / 7.2 / 37 | 201 / 99.55 % / 99 / 162 / 7.5 / 38 |
| `--err 0.05` | 179 / 99.82 % / 99 / 22 / 3.6 / 38 | 293 / 57.55 % / 59 / 163 / 2.0 / 35 |
| `--err 0.10` | 3 / 99.87 % / 99 / 0 / 5.2 / 41 | 594 / 94.98 % / 92 / 396 / 4.2 / 39 |
| `--err 0.15` | 3 / 99.87 % / 99 / 0 / 6.5 / 41 | 201 / 99.55 % / 99 / 162 / 5.7 / 38 |

What it shows: the error limit matters most (too low loses accuracy), a smaller k or w helps noisy data, a smaller
w costs memory, and the minimum overlap has little effect between 35 and 80.

---

## 8. Output files

* **contigs.fa** – FASTA, `contig_N len=L`, longest first, oriented to the reference when one is given.
* **variants.tsv** – one line per variant (see §4.7). `source = reference` lines are differences between
  the reconstruction and the reference (frequency 1); `source = pileup` lines are minor alleles with their
  read support, depth and frequency.
* **stats.txt** – the report from §4.8.

---

## 9. Known limitations and honest notes

* **Repeats longer than a read** cannot be resolved by overlaps. Contigs stop at forks, which costs length, and
  some wrong joins still get through, for example when the copies' edges differ by less than the error limit. They show up as ambiguous junctions or
  contig breaks (`contigs > 1`). The assembler does not use paired-end information.
* **Haploid model.** Fixed differences from a reference require `--ref`; without it only minority alleles in
  the pileup are reported. Heterozygous diploid calling is not implemented as such (the subpopulation model
  approximates it).
* **Very noisy data** fragments the layout unless k is lowered (§7). The fixed band (≤ 32) assumes read-level
  indel counts stay small; very long, error-rich reads would need a larger band.
* **Quality scores** are used in consensus voting but not in overlap detection.
* **Contig ends** with fewer than 2 supporting reads are trimmed, so the reconstruction can be a few bases
  shorter than the genome at each end.
* **Scoring tolerance.** Indel positions are matched within ±5 bases because the same indel can be placed at
  different positions in repeats/homopolymers. The two placements must still produce the same sequence.
* **Memory** is dominated by the seed index and the stored overlaps (~1.6 KB per read at 500k reads);
  genomes far beyond a few megabases would need a disk-backed or sharded index.
* The result for a given input does not depend on the number of threads.
* In one test run with `--min-overlap 80` the program stopped responding. It did not happen again in six repeats
  and the cause is unknown.
