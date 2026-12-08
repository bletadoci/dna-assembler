# The DNA assembler, explained from zero

This guide assumes you know nothing about DNA or about this code. Read it top to bottom the first time.
`DOCUMENTATION.md` is the more technical version; `README.md` is the quick usage guide.

**Contents**
1. [What the program does](#1-what-the-program-does)
2. [The biology you need](#2-the-biology-you-need)
3. [Project structure](#3-project-structure)
4. [How to build and run it](#4-how-to-build-and-run-it)
5. [Input files](#5-input-files)
6. [The algorithm, step by step](#6-the-algorithm-step-by-step)
7. [Output files](#7-output-files)
8. [The simulator, benchmark and tests](#8-the-simulator-benchmark-and-tests)
9. [Settings you can change](#9-settings-you-can-change)
10. [Limits and fixed bugs](#10-limits-and-fixed-bugs)
11. [Glossary](#11-glossary)

---

## 1. What the program does

Imagine you shred many copies of the same book into short strips. Some strips have typos, some are
photocopies of each other, and some were printed backwards. You have to rebuild the book without ever
having seen it.

That is this program:

| In the analogy | In DNA | In this project |
|---|---|---|
| The book | The **genome** | What we want to rebuild |
| A strip of paper | A **read** (about 150 letters) | The input |
| A typo | A **sequencing error** | Must be corrected |
| A rebuilt chapter | A **contig** | The output |
| A real difference from the published edition | A **variant** (mutation) | Reported separately |

The idea: if the **end** of one strip says the same thing as the **start** of another, they probably
belong next to each other. Chain enough of those together and you get the book back.

```
read 1:   ACGTTAGCCA
read 2:        AGCCATTGAC
read 3:              TTGACCGGAT
          --------------------
result:   ACGTTAGCCATTGACCGGAT
```

---

## 2. The biology you need

**DNA is a long string made of 4 letters:** `A`, `C`, `G`, `T`. Each letter is a *base*.
"8,000 bp" means a sequence 8,000 letters long.

**DNA has two strands.** The letters pair up: `A` with `T`, `C` with `G`. The second strand is read in
the opposite direction. So the same piece of DNA can be written two ways:

```
forward:             A A C G T
reverse complement:  A C G T T     (reverse the order, then swap A<->T and C<->G)
```

A sequencing machine picks a strand at random, so the program must treat a read and its **reverse
complement** as the same thing. This idea appears all over the code.

**Sequencing errors** come in three kinds:

| Name | Meaning | Example (`ACGT` is correct) |
|---|---|---|
| Substitution (**SNP** when it is a real variant) | A letter is wrong | `AGGT` |
| Insertion (**INS**) | An extra letter | `ACCGT` |
| Deletion (**DEL**) | A missing letter | `AGT` |

**Coverage** is how many reads, on average, cover each position. "30x coverage" means each letter was
read about 30 times. This is what makes correction possible: if 29 reads say `A` and 1 says `G`, the
`G` is a typo.

**Error or real variant?** Errors are random and rare. A real variant shows up in many reads at the
same position.

---

## 3. Project structure

```
dna-assembler/
├── include/            Header files: WHAT each part offers (declarations)
├── src/                Source files: HOW each part works (the actual code)
├── tests/test_main.cpp Automatic checks that the code works
├── data/sample.*       A small example dataset
├── build/              Compiled programs (created when you build, not in git)
├── out/                Results (created when you run, not in git)
├── CMakeLists.txt      Build instructions for the compiler
├── README.md           Short usage guide and benchmark results
├── DOCUMENTATION.md    Detailed technical documentation
├── EXPLAINED.md        This file
├── EXAMPLE.md          A tiny worked example, start to finish
├── examples/           The data for that example
├── CHAT.md             Saved questions and answers
├── .gitignore          Files git should not save
└── .gitattributes      Git line-ending setting
```

### The code files

| File | Its job | Analogy |
|---|---|---|
| `src/main.cpp` | Reads your command and calls the right part | The front desk |
| `src/assembler.cpp` | Runs all the steps in order | The manager |
| `src/kmer_indeks.cpp` | Quickly finds reads that *might* overlap | The index at the back of a book |
| `src/overlap.cpp` | Checks whether two reads *really* overlap | Holding two strips side by side |
| `src/graph.cpp` | Records which read follows which | A map of connections |
| `src/agreement.cpp` | Fixes errors by voting, finds minority variants | Proofreading |
| `src/mutations.cpp` | Compares the result with a known reference | Marking the exam |
| `src/stats.cpp` | Prints the report | The summary |
| `src/simulator.cpp` | Invents fake test data | Making a practice exam |
| `include/utils.h` | Settings, file reading and writing, timers, threads | The toolbox |

Each `src/x.cpp` has a matching `include/x.h` (except `main.cpp`; `utils.h` has no `.cpp`).
The code has no comments; this guide and `DOCUMENTATION.md` explain it.

### How they connect

```
main.cpp
  ├── simulate ──> simulator.cpp ──> writes fake data files
  └── assemble ──> assembler.cpp
                     1. remove duplicates   (assembler.cpp)
                     2. build index         (kmer_indeks.cpp)
                     3. find overlaps       (kmer_indeks.cpp + overlap.cpp)
                     4. build graph         (graph.cpp)
                     5. walk the graph      (assembler.cpp)
                     6. correct errors      (agreement.cpp)
                     7. find variants       (agreement.cpp + mutations.cpp)
                     8. report              (stats.cpp)
```

CMake builds three things: `dnacore` (a library with all the logic), `dnaasm.exe` (the program you
run) and `dnatests.exe` (the tests).

---

## 4. How to build and run it

Open **"x64 Native Tools Command Prompt for VS 2022"** from the Start menu, go to the project folder,
then:

```
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

Run the tests:

```
build\dnatests.exe
```

Assemble the sample data:

```
build\dnaasm.exe assemble --reads data/sample.reads.fq --ref data/sample.ref.fa --truth data/sample.truth.tsv --out out/sample
```

Reading that command:

| Part | Meaning |
|---|---|
| `assemble` | What to do (the others are `simulate` and `bench`) |
| `--reads ...` | The input reads. **Required** |
| `--ref ...` | The known genome, used only to grade the result. Optional |
| `--truth ...` | The list of variants that should be found, used only to grade. Optional, needs `--ref` |
| `--out out/sample` | Start of the output file names |

---

## 5. Input files

The sample data is **fake**, made by the simulator, so that the right answer is known.

### 5.1 `data/sample.reads.fq`: the reads (the real input)

This is the **FASTQ** format. Each read takes 4 lines:

```
@r0                       1. name of the read (starts with @)
CGCGGTCGCGGATAGCGT...     2. the DNA letters
+                         3. separator
DGJEAFCBFCECBFCCDD...     4. quality: one character per DNA letter
```

The sample has 1,600 reads (6,400 lines).

**Quality characters** say how sure the machine is about each letter. Take the character's ASCII code
and subtract 33 to get the score Q (called the *Phred score*).

| Character | Q | Chance the letter is wrong |
|---|---|---|
| `+` | 10 | 1 in 10 |
| `5` | 20 | 1 in 100 |
| `?` | 30 | 1 in 1,000 |
| `D` | 35 | about 1 in 3,000 |
| `I` | 40 | 1 in 10,000 |

The program uses Q as the strength of each letter's vote during error correction.

The program also accepts **FASTA** (a `>name` line followed by the sequence, no quality) or a plain
file with one sequence per line. Any letter other than A, C, G, T is turned into `A` with the lowest
quality. Spaces at the end of a line are ignored. A FASTQ file that is cut off or missing its `+` line
is rejected with a message.

### 5.2 `data/sample.ref.fa`: the reference genome

```
>reference
TGAGGCACGTGGTAGCCTAACCCACCTTTCGCGCTCCAAGCACTGGTG...
```

One sequence of 8,000 letters, wrapped at 80 per line. **The assembler does not use it to build the
result.** It is used afterwards to measure accuracy and to give variants a position.

### 5.3 `data/sample.truth.tsv`: the answer key

A table separated by tabs, listing the differences deliberately planted between the sample and the
reference:

```
#type  pos   ref   alt   freq
SNP    790   T     G     1
DEL    2199  GGG   -     1
INS    3713  -     CTC   1
DEL    5029  AG    -     0.3
```

| Column | Meaning |
|---|---|
| `type` | `SNP`, `INS` or `DEL` |
| `pos` | Position in the reference. Counting starts at **0** |
| `ref` | Letters in the reference (`-` = none) |
| `alt` | Letters in the sample (`-` = none) |
| `freq` | Share of the DNA copies that carry it. `1` = all of them, `0.3` = about 30% |

So row 1 means: at position 790 the reference has `T`, but the sample has `G`.

The rows with `0.3` model a **mixed sample**: about 30% of the reads come from a slightly different
version of the genome (for example a subgroup of cells or viruses).

---

## 6. The algorithm, step by step

The numbers in each step come from the sample run.

### Step 1: Remove duplicates

Identical reads (including one that is the reverse complement of another) are kept only once. The
program remembers how many copies there were.

How: it turns each sequence into a number (a *hash*) and looks it up in a table, which is much faster
than comparing text with text.

*Sample: 1,600 reads, 25 duplicates, 1,575 left.*

### Step 2: Build a k-mer index (`kmer_indeks.cpp`)

**The problem:** comparing every read with every other read means about 1.3 million comparisons for
1,600 reads, and 125 billion for 500,000 reads. Far too slow.

**The trick:** two reads that overlap must share some short exact pieces. A piece of length k is a
**k-mer**. With k = 4:

```
sequence:  ACGTAC
k-mers:    ACGT, CGTA, GTAC
```

The program uses k = 16.

Storing every k-mer would take a lot of memory, so it stores only **minimizers**: from every group of
6 neighbouring k-mers (`w` = 6), only the one with the smallest hash value. Two reads that share a
stretch of DNA pick the same minimizers there, so nothing important is lost.

```
k-mers:     k1  k2  k3  k4  k5  k6  k7
hash:       88  41  97  12  60  73  55
window 1:  [88  41  97  12  60  73]       -> keep k4
window 2:      [41  97  12  60  73  55]   -> k4 again (already kept)
```

For each k-mer, the smaller of the forward and reverse-complement versions is used, so both strands
give the same key. All minimizers go into one sorted list, searched with **binary search**.

*Sample: 59,701 minimizers stored.*

### Step 3: Find overlaps (`kmer_indeks.cpp`, then `overlap.cpp`)

**3a. Candidates.** For each read, look up its minimizers to see which other reads have them. Then
check that the shared pieces agree on **how far the two reads are shifted** from each other (called
the *diagonal*):

```
read A:  position 40 has k-mer X      position 70 has k-mer Y
read B:  position  0 has k-mer X      position 30 has k-mer Y
shift:   40 - 0 = 40                  70 - 30 = 40     they agree
```

At least 2 pieces must agree. A k-mer found more than 100 times is ignored, because it comes from a
repeated region and tells us nothing.

**3b. Verification.** Line the two reads up at that shift and count the **edit distance**: the fewest
single-letter changes (substitute, insert, delete) that turn one overlapping part into the other.

```
ACGTA
AC-TA     edit distance = 1 (one deletion)
```

This uses **dynamic programming**: fill a table where each cell is the best cost of matching the first
i letters of one string with the first j letters of the other. Two speed-ups:

- **Banded:** only cells near the diagonal are filled, because the strings are nearly aligned already.
- **Early stop:** give up as soon as there are too many errors.

An overlap is accepted if it is at least **50 letters** long with at most **10%** errors. If the reads are
noisy, the program notices (by checking a sample first) and allows up to **15%**.

**3c. Classification.**

```
Dovetail (useful):            Containment (adds nothing new):
A:  ===========               A:  ===============
B:        ===========         B:      ======
```

*Sample: 43,917 comparisons instead of 1,279,200 (3.4%). 35,873 overlaps accepted. 1,186 reads are
contained inside other reads.*

### Step 4: Build the overlap graph (`graph.cpp`)

A **graph** is dots (*nodes*) joined by arrows (*edges*):

- node = a read in one direction (so every read has 2 nodes: forward and reversed)
- edge A → B = "B continues where A leaves off"
- score of an edge = overlap length × identity (longer and cleaner is better)

Contained reads are left out of the graph. They come back in step 6.

**Transitive reduction** (Myers' algorithm) removes shortcut arrows:

```
before:   A ──> B ──> C          after:   A ──> B ──> C
          └───────────^
```

`A → C` says nothing new, because we can get there through B.

**Choosing the path (greedy).** Sort the remaining edges from best to worst score. Accept each one
only if:

- the first node has no next node yet, and
- the second node has no previous node yet, and
- it would not create a loop (checked with **union-find**, a structure that tracks which reads are
  already connected).

"Greedy" means it takes the best choice available right now and never goes back.

If the second-best choice at a node is at least 90% as good as the best, it is counted as an
**ambiguous junction**, often a sign of a repeated region.

**Stopping at forks.** If two next reads are about equally good but do not overlap each other, they lead
into different DNA, usually because a stretch appears twice. The program stops there instead of guessing:

```
              ┌── ...GGTTCA
...ACGTACGT ──┤                 -> the contig ends at the fork
              └── ...TTAGCC
```

This gives shorter contigs but far fewer wrongly glued ones.

*Sample: 4,746 edges reduced to 784, then 388 chosen. No ambiguous junctions.*

### Step 5: Walk the chains into contigs (`assembler.cpp`)

Find the start of each chain, follow the arrows, and glue on only the **new** part of each next read:

```
ACGTTAGCCA
     AGCCATTGAC        new part: TTGAC
=> ACGTTAGCCATTGAC
```

Chains with fewer than 3 reads are thrown away. This first draft still contains typos.

*Sample: 389 reads in one chain, giving 1 contig.*

### Step 6: Error correction (`agreement.cpp`)

Place **all** unique reads (including the contained ones) back onto the draft and let them vote on
every position:

```
draft:    A C G T A C G
read 1:   A C G T A
read 2:     C G A A C G
read 3:       G T A C G
vote:     A C G T A C G      position 4: T, A, T  ->  T wins
```

- Votes are weighted by quality score.
- If most reads say "this letter should not be here", it is deleted.
- If most reads have an extra letter at a spot (at least 2 of them), it is inserted.
- Ends supported by fewer than 2 reads are cut off.

This is done **2 times**, because a cleaner draft lets reads line up better the second time. Contigs
shorter than 150 letters are then dropped.

### Step 7: Find variants

There are two different methods, matching the `source` column in the output.

**7a. `reference`: compare the contig with the reference** (`mutations.cpp`). Only if `--ref` is given.
1. If the contig is backwards, flip it.
2. Find long exact matches (24 letters that occur only once in the reference) as *anchors*.
3. Keep the longest set of anchors that are in the right order.
4. Align the gaps between anchors letter by letter. Every difference is a variant.

This finds variants that **most** reads carry, since they won the vote and are in the contig.

**7b. `pileup`: look for minority letters** (`agreement.cpp`). Map the reads once more. At each
position, if a letter *different* from the contig is supported by **at least 4 reads and at least 20%
of the reads there**, report it.

This finds variants that only **some** copies carry. Random errors rarely pass this limit. Extra
letters (insertions) in the first or last 12 positions of a contig are not reported this way, because
reads sticking out past the end look like insertions.

### Step 8: Grade and report (`stats.cpp`)

If `--truth` was given, the found variants are compared with the answer key. SNPs must match position
and letter exactly. Insertions and deletions may be written up to 5 positions apart, but they must
produce **exactly the same DNA**. Grading needs `--ref`, because without it the found variants have no
position in the reference.

---

## 7. Output files

With `--out out/sample` you get three files.

### 7.1 `out/sample.contigs.fa`: the rebuilt genome

```
>contig_1 len=7985
CCTAACCCACCTTTCGCGCTCCAAGCACTGGTGTCAATCTCGAGGGGGG...
```

FASTA format: a header line with the name and length, then the sequence. **This is the main result.**
With several contigs, they are listed longest first.

*Sample: one contig of 7,985 letters. It starts at position 15 of the reference, so the first 15
letters are missing (ends are the hardest part because few reads cover them).*

### 7.2 `out/sample.variants.tsv`: the differences found

```
#type ref_pos contig contig_pos ref alt freq     support depth source
SNP   790     0      775        T   G   1        0       0     reference
DEL   5029    0      5014       AG  -   0.32     16      50    pileup
```

| Column | Meaning |
|---|---|
| `type` | `SNP`, `INS` or `DEL` |
| `ref_pos` | Position in the reference, starting at 0 (`-1` = unknown, e.g. no `--ref`) |
| `contig` | Which contig, starting at 0 (so `0` is `contig_1`) |
| `contig_pos` | Position inside that contig |
| `ref` | Original letters (`-` = none) |
| `alt` | New letters (`-` = none) |
| `freq` | Share of reads with the variant |
| `support` | Number of reads showing it |
| `depth` | Number of reads covering that position |
| `source` | `reference` or `pileup` (see step 7) |

For `reference` rows, `support` and `depth` are `0` and `freq` is `1` as placeholders: they were not
counted.

Row 2 in words: at reference position 5029, the letters `AG` are missing in 16 of 50 reads (32%).

The same insertion or deletion can sometimes be written at a slightly different position. For example
the truth file has `INS 6743 AC` and the output has `INS 6742 CA`: both produce exactly the same DNA.

### 7.3 `out/sample.stats.txt`: the report card

The same text that is printed on screen.

| Line | Sample | Meaning |
|---|---|---|
| reads total | 1600 | Reads in the input |
| duplicates removed | 25 | Exact copies |
| contained reads | 1186 | Reads that sit fully inside another |
| reads placed in layout | 389 | Reads used to build the draft |
| reads incorporated | 100% | Reads that fit the final result |
| indexed seeds | 59701 | Minimizers stored |
| candidate comparisons | 43917 | Pairs actually checked (3.4% of all pairs) |
| overlaps identified | 35873 | Pairs that really overlap |
| allowed overlap error | 0.100 | Error limit chosen for this data |
| avg overlap identity | 0.976 | Overlapping parts agree 97.6% |
| avg overlap length | 100.988 | In letters |
| edges (before/after TR) | 4746 / 784 | Graph arrows before and after removing shortcuts |
| links chosen | 388 | Arrows chosen for the path |
| ambiguous junctions | 0 | Places with two similarly good choices |
| contigs | 1 | Pieces in the result. Fewer is better |
| reconstruction length | 7985 | Total letters rebuilt |
| largest contig / N50 | 7985 / 7985 | **N50**: half of all letters are in contigs at least this long |
| reference covered | 99.81% | How much of the real genome was rebuilt |
| wrong joins | 0 | Places where a contig jumps to an unrelated part of the genome |
| edit distance | 25 | Letters that differ from the reference, including missing ones |
| accuracy (identity) | 99.6875% | `1 - 25 / 8000` |
| planted variants | 10 | In the answer key |
| reported variants | 10 | Found by the program |
| TP | 10 | True positives: correctly found |
| FP | 0 | False positives: false alarms |
| FN | 0 | False negatives: missed |
| time / peak memory | about 0.4 s / 8 MB | Varies by computer |

**About the 99.69% accuracy:** the 25 differences are not mistakes in the assembly. 15 are the missing
letters at the start, and 10 are real planted variants (the ones with `freq` 1). The contig matches
the true sample letter for letter from position 15 to the end.

---

## 8. The simulator, benchmark and tests

### `simulate`: make your own test data

```
build\dnaasm.exe simulate --out data/mine --genome 100000 --cov 30 --het-frac 0.3
```

It invents a random genome, copies some pieces to create repeats, plants variants, then cuts out noisy
reads from random places and strands. It writes `data/mine.reads.fq`, `data/mine.ref.fa` and
`data/mine.truth.tsv`. The same `--seed` always gives the same data.

| Option | Default | Meaning |
|---|---|---|
| `--genome` | 100000 | Genome length |
| `--cov` | 30 | Coverage |
| `--read-len` / `--read-sd` | 150 / 25 | Average read length and spread |
| `--sub` / `--ins` / `--del` | 0.008 / 0.001 / 0.001 | Error rates per letter |
| `--mut-rate` | 0.001 | Planted variants per letter |
| `--het-frac` | 0 | Share of reads from the second version |
| `--dup` | 0.02 | Share of duplicated reads |
| `--repeats` / `--repeat-len` | 2 / 120 | Repeated regions |
| `--even` | off | Even coverage instead of uneven |
| `--no-qual` | off | Write FASTA without quality |

### `bench`: measure speed

```
build\dnaasm.exe bench --sizes 1000,5000,20000 --csv out/bench.csv
```

Simulates and assembles several dataset sizes and writes one line of statistics for each.

### `dnatests`: check the code

Checks reverse complement, edit distance, minimizers, overlap detection, the index, read alignment,
that reported insertions and deletions are correct (also near contig ends), that the grading compares
their letters, that damaged input files are rejected, and one full run on a 30,000-letter genome. `all tests passed` means everything is fine.

---

## 9. Settings you can change

Add these to the `assemble` command.

| Option | Default | Meaning | If you raise it |
|---|---|---|---|
| `-k` | 16 | k-mer length (8 to 31) | Fewer false matches, but errors break more seeds |
| `-w` | 6 | Minimizer window | Less memory, less sensitive |
| `--min-overlap` | 50 | Shortest accepted overlap | Safer joins, maybe more contigs |
| `--err` | automatic (0.10 to 0.15) | Allowed error rate in an overlap | Accepts noisier (and more wrong) overlaps |
| `--min-hits` | 2 | Shared seeds needed | Fewer candidates |
| `--max-occ` | 100 | Ignore k-mers seen more often than this | Repeats are considered more |
| `--rounds` | 2 | Error-correction passes | Cleaner but slower |
| `--min-support` | 4 | Reads needed for a minority variant | Fewer false alarms, more misses |
| `--min-frac` | 0.20 | Share needed for a minority variant | Same |
| `--min-contig` | 150 | Shortest contig kept | Hides small pieces |
| `--threads` | all | CPU threads | Faster |

For noisy data (about 4% errors), `README.md` recommends adding `-k 11 -w 4`.

---

## 10. Limits and fixed bugs

### Limits

A **limit** is not a bug and not a build error. The program compiles and works as designed, but there
are things it cannot do with the data it is given.

- **Long repeats** (longer than a read) cannot be resolved, so the result breaks into several contigs
  or may join the wrong pieces.
- **Contig ends** with few reads are cut off.
- **Greedy path selection** can make a wrong choice and never reconsiders it. Stopping at forks prevents
  most, but not all, wrong joins.
- **Rare variants** below 20% or 4 reads are not reported.

### Fixed bugs

**1. Wrong letters or position in reported insertions and deletions** (`src/mutations.cpp`).
The aligner sometimes sees one insertion as two small ones with a matching letter between them. The
code glued them together but forgot that letter. In the sample the truth was `INS 3713 CTC`, but the
report said `INS 3712 TCC`, which is different DNA. Deletions had the same problem. The contigs were
always correct; only the variant report was wrong.

*Fix:* the function `mergeSplitIndel` merges two pieces only when one insertion or deletion gives
exactly the same DNA, and otherwise reports both. The sample now reports `INS 3713 CTC`.

**2. The grading hid bug 1.** It compared only the lengths of insertions and deletions, so wrong
letters still counted as correct. *Fix:* it now checks that both produce the same DNA.

Effect on the benchmark (`bench`, same simulated data before and after):

| Reads | Found before | Found after | False alarms before | after |
|---:|---:|---:|---:|---:|
| 20,000 | 98 / 99 | 99 / 99 | 2 | 0 |
| 300,000 | 1422 / 1428 | 1423 / 1428 | 14 | 12 |
| 500,000 | 2364 / 2370 | 2366 / 2370 | 16 | 12 |

**3. The build failed with Visual Studio** (`CMakeLists.txt`). Warning options meant for another
compiler (GCC) were passed to it. Each compiler now gets its own options.

**4. Results were lost if the output folder did not exist** (`src/main.cpp`). The program printed a
warning, saved nothing and still reported success. *Fix:* it creates the folder, and reports an error
if a file cannot be written.

**5. Crashes on bad settings** (`src/main.cpp`), such as `-w 0`, `--read-len 0` or a tiny genome.
*Fix:* they are now rejected with a message. The simulator needs a genome of at least 500 letters.

**6. Wrong frequency for some multi-letter deletions** (`src/agreement.cpp`). `freq` could disagree
with `support / depth`. *Fix:* it is recalculated when the letters are combined.

**7. Misleading wording.** The report said "mutual-best links", but the program picks links greedily
(step 4). The line now says "links chosen".

**8. False variants near the ends of a contig** (`src/mutations.cpp`). One missing or extra letter
close to an end was reported together with a second change that did not exist. In a test with 2,000
such cases the old code got all of them wrong. *Fix:* the outer end of the reference is no longer
forced to line up with the end of the contig. A change of 2 or 3 letters near an end can still be
written as several 1-letter changes, never needing more edits than the truth.

**9. False insertions from reads sticking out past a contig end** (`src/agreement.cpp`). *Fix:*
minority insertions in the first or last 12 positions are no longer reported. A real one there is
now missed.

**10. One deletion reported as two** (`src/agreement.cpp`) when a single-letter variant sat on the
same spot. *Fix:* the deletion is joined even with another variant in between.

**11. A contained read was treated as a normal overlap** (`src/overlap.cpp`) when both reads started
at the same letter. *Fix:* it is now marked contained. In the sample the contig and variants are the
same, and false "ambiguous junctions" drop from 12 to 0.

**12. Input files were misread** (`include/utils.h`). A byte-order mark (added by some Windows
editors) broke the first record, a space at the end of a line became an extra `A`, and a cut-off
FASTQ file was accepted with reads silently dropped. *Fix:* the first two are ignored, and a damaged
file is rejected with a message.

**13. `--truth` without `--ref` scored every variant as wrong** (`src/main.cpp`). *Fix:* the program
now says that `--ref` is needed.

**14. More bad settings** (`src/main.cpp`). `simulate --del 1` ran forever, and text in place of a
number was silently read as 0. *Fix:* both are rejected with a message.

Effect of 8 to 14 on the benchmark: results are unchanged up to 300,000 reads. At 500,000 reads,
contigs went from 8 to 7 and false alarms from 12 to 10.

**15. Different results from the same input** (`src/assembler.cpp`). The order in which threads finished
changed the output on noisy data. *Fix:* overlaps are sorted before use.

**16. Wrong joins wrecked the score** (`src/mutations.cpp`). A contig glued from two distant places was
reported as a deletion of thousands of letters, and accuracy could fall below zero (-80% in one test).
*Fix:* such places are counted as **wrong joins** and each part is scored on its own.

**17. Wrong joins at repeats** (`src/graph.cpp`). *Fix:* contigs stop at forks (step 4). In a test with
300-letter repeats, wrong joins fell from 10 to 2, while contigs rose from 21 to 56. Normal test data went
from 1 contig to 3. The small repeat example in `EXAMPLE.md` got worse.

**18. Noisy reads broke the result into many pieces** (`src/assembler.cpp`). The 10% limit was too strict.
*Fix:* it rises to 15% for noisy data. With 2% errors, contigs fell from 23 to 4 and false alarms from 18
to 4; with 4% errors, from 544 to 201 and from 561 to 162.

**One problem seen but not solved:** in one run with `--min-overlap 80` the program froze. It did not
happen again in six repeats.

**Code cleanup:** the code now uses `using namespace std;`, and unused pieces were removed (including the
`--verbose` option, which did nothing).

### Why the limits above are not "fixed"

They are not coding mistakes. A repeat longer than a read looks identical in every read taken from
it, so no program can tell the copies apart without longer reads or paired reads. Positions that few
reads cover simply carry too little information. The variant thresholds trade missed variants against
false alarms, and you can move them with `--min-support` and `--min-frac`. A smarter way of choosing
the path than "greedy" is possible, but it is a redesign rather than a bug fix.

---

## 11. Glossary

| Term | Meaning |
|---|---|
| **Base / bp** | One DNA letter / "base pairs", the unit of length |
| **Genome** | The complete DNA sequence |
| **Read** | A short piece produced by a sequencing machine |
| **Reference** | A known genome used for comparison |
| **Contig** | A continuous stretch rebuilt from reads |
| **Assembly** | Rebuilding a genome from reads |
| **Reverse complement** | The same DNA written from the other strand |
| **Coverage / depth** | How many reads cover a position |
| **k-mer** | A substring of length k |
| **Minimizer / seed** | The chosen representative k-mer of a window |
| **Overlap** | The end of one read matching the start of another |
| **Edit distance** | Fewest single-letter changes between two strings |
| **Consensus** | The sequence decided by majority vote |
| **Pileup** | All read letters stacked at each position |
| **Variant** | A real difference from the reference |
| **SNP / INS / DEL** | One letter changed / letters added / letters removed |
| **Phred score** | Quality of a letter; higher is better |
| **N50** | A measure of how long the contigs are; higher is better |
| **FASTA / FASTQ** | Text formats for DNA, without / with quality |
| **TSV** | Table with tab-separated columns; opens in Excel |
