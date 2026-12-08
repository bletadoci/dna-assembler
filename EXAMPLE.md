# A worked example, start to finish

A tiny dataset with mistakes planted on purpose, so you can watch the program deal with each one.
All results here come from a real run. The files are in `examples/`.

Positions are counted from **0**.

## 0. Run it yourself

```
build\dnaasm.exe assemble --reads examples/tiny.reads.fq --ref examples/tiny.ref.fa --truth examples/tiny.truth.tsv -k 8 -w 2 --min-overlap 15 --min-contig 30 --out out/tiny
```

The extra settings are smaller than the defaults because this example is tiny
(40-letter reads instead of 150).

## 1. The truth (the program does not know this)

**Reference** (the "textbook" genome, 120 letters):

```
AACCAAGTTACTGGCTGTGTACACAGACGGATTTATGAGGTAGACAATAGACGTGTTATGCGTAACGTGACACCCTGAGTATAAACACTGTAGACCTTAGTCCTCGTAGATGCCCTAGGT
```

**Our sample** differs from it in two real ways (these are mutations, not mistakes):

| Position | Reference | Sample | Who has it |
|---:|:-:|:-:|---|
| 45 | A | G | every copy |
| 80 | A | G | 40% of copies |

## 2. The input: 24 reads

21 reads of 40 letters, starting every 4 letters, plus 3 extras. These problems were planted:

| # | Problem | Read | Detail |
|--:|---|---|---|
| 1 | **Wrong letter** (substitution) | `read03` | position 30: `A` read as `G` |
| 2 | **Missing letter** (deletion) | `read06` | position 55: `T` lost |
| 3 | **Extra letter** (insertion) | `read09` | extra `C` before position 62 |
| 4 | **Unreadable letter** | `read12` | position 70 is `N` |
| 5 | **Other strand** | `read02`, `read07`, `read14` | written as reverse complement |
| 6 | **Exact copy** | `dup04` | same as `read04` |
| 7 | **Copy on the other strand** | `dup05` | `read05` reversed |
| 8 | **Read inside other reads** | `short` | only 25 letters |
| 9 | **Reads in random order, positions unknown** | all | the program only sees letters |

## 3. Step by step

### Step 1: Load and clean

`N` is not A, C, G or T, so it becomes `A` with the **lowest quality score**. It is now a probably-wrong
letter that will barely count in any vote.

### Step 2: Remove duplicates

`dup04` matches `read04` letter for letter. `dup05` matches `read05` once flipped. Both are set aside.

**24 reads → 22 unique.**

### Step 3: Index

Every read is cut into short pieces (8 letters here) and a selection of them is stored: 473 in total.
Reads that share a piece, such as `GTGTACAC`, become candidates for overlapping.

### Step 4: Find overlaps

**An overlap with a mistake in it** (`read03` and `read04`):

```
read03:  GGCTGTGTACACAGACGGGTTTATGAGGTAGACGATAGAC
read04:      GTGTACACAGACGGATTTATGAGGTAGACGATAGACGTGT
                           ^ one difference in 36 letters = 97% match -> accepted
```

The program does not require a perfect match. That is how reads with mistakes can still be joined.

**A read from the other strand** (`read02`) looks unrelated until it is flipped:

```
as given:  ATCGTCTACCTCATAAATCCGTCTGTGTACACAGCCAGTA
flipped:   TACTGGCTGTGTACACAGACGGATTTATGAGGTAGACGAT     now it fits at position 8
```

**The short read** fits completely inside longer reads, so it is marked *contained* and skipped for
now.

Result: 127 pairs checked (out of 276 possible), 108 overlaps accepted.

### Step 5: Build the graph and pick the path

198 arrows, reduced to 40 by removing shortcuts, then 20 links chosen. They connect 21 reads into
**one chain**.

### Step 6: Glue the reads into a draft

The draft is **not yet right**. Here is the worst stretch:

```
true sample:  TTATGCGT-AACGTGAC-ACCCTGAGTATAAAC
first draft:  TTATG-GTAAACGTGACAACCCT-AGTGTAAAC
                   ^  ^        ^     ^  ^
```

Gluing just copies letters from one read after another. Reads with a missing or extra letter throw the
joins off by one, and one spot took the 40% version (the last `^`).

### Step 7: Fix mistakes by voting

All 22 unique reads are laid on the draft and vote on every position. A confident letter counts for
more than a doubtful one.

| Position | The vote | Winner | Mistake fixed |
|---:|---|:-:|---|
| 30 | 7 reads say `A`, 1 says `G` (low quality) | `A` | wrong letter |
| 55 | 10 reads have the `T`, 1 does not | `T` kept | missing letter |
| 62 | 10 reads have nothing extra, 1 has a `C` | nothing added | extra letter |
| 70 | 10 reads say `C`, 1 says `A` (the old `N`) | `C` | unreadable letter |
| 80 | 6 reads say `A`, 4 say `G` | `A` | majority wins |

The draft's own gluing errors are fixed by the same vote.

**The ends:** the first 4 and last 4 letters are covered by only one read. One read cannot be checked
against anything, so they are **cut off**.

Result after correction (112 letters), which matches the true sample from position 4 to 115 exactly:

```
AAGTTACTGGCTGTGTACACAGACGGATTTATGAGGTAGACGATAGACGTGTTATGCGTAACGTGACACCCTGAGTATAAACACTGTAGACCTTAGTCCTCGTAGATGCCCT
```

### Step 8: Tell mistakes apart from mutations

```
#type ref_pos contig contig_pos ref alt freq support depth source
SNP   45      0      41         A   G   1    0       0     reference
SNP   80      0      76         A   G   0.4  4       10    pileup
```

| Difference | Reads showing it | Verdict |
|---|---|---|
| Position 45 | all | **Mutation**: it is in the contig and differs from the reference |
| Position 80 | 4 of 10 | **Mutation in part of the sample**: at least 4 reads and at least 20% |
| Positions 30, 55, 62, 70 | 1 each | **Mistakes**: too few reads, ignored |

### Step 9: The score

| Measure | Result |
|---|---|
| Mutations found | 2 of 2 |
| False alarms | 0 |
| Reads used | 24 of 24 |
| Accuracy against the reference | 92.5% |

The 92.5% looks low only because the genome is tiny. The 9 differences are the 8 trimmed end letters
and the 1 real mutation at position 45. None is an uncorrected mistake.

---

## 4. When things go wrong

Not every problem can be repaired. Three more small runs:

### A. A stretch that no read covers

```
build\dnaasm.exe assemble --reads examples/gap.fq --ref examples/gap.ref.fa -k 8 -w 2 --min-overlap 15 --min-contig 30 --out out/gap
```

The reads cover the two ends of a 200-letter genome, with nothing in the middle.

**Result: 2 contigs** of 72 letters each, 72% of the genome. The program cannot invent letters it never
saw, and does not try to.

### B. A repeat longer than a read

```
build\dnaasm.exe assemble --reads examples/repeat.fq --ref examples/repeat.ref.fa -k 8 -w 2 --min-overlap 15 --min-contig 30 --out out/repeat
```

The same 60 letters appear twice, and reads are only 40 long.

**Result: 4 contigs** (112, 84, 80 and 68 letters) and 1 *ambiguous junction*. The program stops where
the path forks, so the genome comes out in pieces covering 94.7% of it.

Three pieces are correct. The 68-letter one is a **wrong join**: it has 4 letters from before the first
copy, the repeat, then 4 letters from after the second copy. With so few letters outside the repeat, the
difference is smaller than the allowed error. With default settings, pieces under 150 letters are thrown
away; this example keeps pieces from 30 letters up.

### C. A damaged input file

```
build\dnaasm.exe assemble --reads examples/broken.fq --out out/broken
```

A read has 8 letters but only 3 quality characters.

**Result:** it stops with `quality length mismatch for read bad`.

---

## 5. Other ways it can be fooled

| Situation | What happens |
|---|---|
| The same mistake in 4 or more reads, and at least 20% of them | Reported as a mutation (a false alarm) |
| A real mutation in fewer than 4 reads, or under 20% | Not reported (a miss) |
| A mutation in about 50% of copies | The vote is close to a tie, so either version may end up in the contig |
| Very many mistakes per read | Overlaps are rejected and the result breaks into small pieces (try `-k 11 -w 4`) |
