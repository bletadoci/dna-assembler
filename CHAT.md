> **ME:** with dna bro not woith catsatonthemat bro OMGGGGGG

```
REAL DNA (program never sees this):

ATGCCGTAAGCTTGA
```

**1. It gets broken pieces, mixed up, one with a mistake:**

```
TAAGCTT
ATGCCGT
AGCTTGA
CCGTCAGC     <- has a mistake
CGTAAGC
```

**2. It lines up the matching letters:**

```
ATGCCGT
   CCGTCAGC
    CGTAAGC
      TAAGCTT
        AGCTTGA
       ^
       LOOK AT THIS COLUMN
```

**3. It votes on that column:**

```
C   <- from CCGTCAGC
A   <- from CGTAAGC
A   <- from TAAGCTT
```

**A wins, 2 against 1. The C was a mistake.** ❌

**4. It reads straight down every column and gets:**

```
ATGCCGTAAGCTTGA     ✅ same as the real DNA
```

**Mistake or mutation?**

- **1 piece** says something different → mistake, ignore it
- **Many pieces** say something different → mutation, report it (the real program needs at least 4 pieces and at least 20%)

---

> **ME:** okay so we have mistake or mutation? so mistake is machine??? mutation is real mutation? so when its mistake it gets fixed? and if its mutatin report it? what about when it finds mutation is it in my code and how does it decide that its a substitution, insertion and deletion? do it the same way as the last example

**Yes, you got it:**

| | Who caused it | What the program does |
|---|---|---|
| **Mistake** | The machine misread | Fixes it |
| **Mutation** | The DNA really is different | Reports it |

**How does it know which type?** It lines up two DNA strings and looks at *what doesn't match*. `REF` is the normal DNA, `YOU` is what it built from the pieces.

**1. Substitution (SNP): a letter is SWAPPED**

```
REF:  ATGCCGTAA
YOU:  ATGCTGTAA
          ^
          C became T
```

**2. Insertion (INS): a letter is ADDED**

```
REF:  ATGCC-GTAA
YOU:  ATGCCAGTAA
           ^
           extra A
```

**3. Deletion (DEL): a letter is MISSING**

```
REF:  ATGCCGTAA
YOU:  ATGCC-TAA
           ^
           G is gone
```

The `-` is just an empty space so the other letters stay lined up.

**Where is this in your code?** Two places:

| Case | Example | File |
|---|---|---|
| **All** pieces have the change | compares `YOU` with `REF` | `src/mutations.cpp`, around line 296 |
| **Only some** pieces have it | counts the votes in each column | `src/agreement.cpp`, `variantPass`, line 261 |

The rule that separates mistake from mutation in the second case is `src/agreement.cpp:278`. It says: **fewer than 4 pieces, or less than 20%? Skip it, it's a mistake.** (Added letters get the same check a bit further down.)

⚠️ If **all** pieces have the change, the vote can't spot it, because everyone agrees. It only shows up by comparing with `REF`, so you need to give the program `--ref`.

---

> **ME:** who is you??

`YOU` was a bad label, sorry. It's not you or me. It means **the DNA of the sample**, the one the program built from the pieces.

```
REF:     ATGCCGTAA     <- the "normal" DNA, already known (the file you give with --ref)
SAMPLE:  ATGCTGTAA     <- the DNA the program built from the pieces
             ^
             mutation: C became T
```

Think of a sick person:

- **REF** = how healthy human DNA normally looks
- **SAMPLE** = that person's DNA

Where they differ = **mutation**.

---

> **ME:** so it checks for mutation after it reconstructs and checks for mistake?

**Yes, exactly.** The order is:

```
1. BUILD     line up the pieces           ATGCTGTCA   <- rough, may have mistakes
                    ↓
2. FIX       vote on every column         ATGCTGTAA   <- mistake fixed (C → A)
                    ↓
3. MUTATIONS compare with REF             ATGCCGTAA   <- REF
                                              ^
                                              mutation: C became T
```

Fixing comes first so that a machine mistake doesn't get reported as a mutation.

One small addition: in step 3 it also **looks at the votes again**. If a good chunk of the pieces (at least 4 and at least 20%) disagree with the winner, that's a mutation only *some* of the DNA copies have, and it reports that too.

---

> **ME:** what is ref?

**REF = reference = a DNA sequence that is already known**, used to compare against.

It's the **answer sheet for "what normal looks like."** Scientists have already read the normal human DNA, so when they read a new person's DNA, they compare the two.

```
REF:     ATGCCGTAA    <- already known, from a file
SAMPLE:  ATGCTGTAA    <- just built from the pieces
             ^
             different here = mutation
```

- The program does **not** use REF to build the DNA, only to compare **afterwards**.
- It's **optional**. Without it, the program still builds and fixes, but can't tell you about mutations that **all** pieces have.

In your project it's this file: `data/sample.ref.fa` (a made-up one for testing, not real human DNA).

---

> **ME:** so it searches for a similar string in ref and if it cant find its mutated?

**Almost.** It doesn't give up on a string it can't find. It first finds **where the sample fits** in REF, then compares **letter by letter**.

**1. Find parts that match exactly** (called "anchors"):

```
REF:     ATGCCGT C AGGTTAC
SAMPLE:  ATGCCGT T AGGTTAC
         ^^^^^^^   ^^^^^^^
         same!     same!
```

**2. Look at what's stuck between them:**

```
REF:     ATGCCGT [C] AGGTTAC
SAMPLE:  ATGCCGT [T] AGGTTAC
                  ^
                  mutation: C became T
```

So the matching parts tell it **where it is**, and the non-matching bit in between **is the mutation**.

In the real code the exact-match parts must be **24 letters** long, so it doesn't match the wrong place by luck. I used 7 here to keep it short.

---

> **ME:** how long is the string that we search in ref?

**24 letters.**

```
ATGCCGTAAGCTTGACCGTAGGCA
|------- 24 letters ----|
```

It takes every 24-letter piece of the built DNA and looks for it in REF. It only counts pieces that appear **exactly once** in REF, so it knows for sure where it belongs.

Don't mix it up with the other number in your code:

| Length | Used for |
|---|---|
| **16** letters | finding which pieces overlap (**building**) |
| **24** letters | finding the spot in REF (**mutations**) |

---

> **ME:** how long is the output before searching

**There's no fixed length.** The built DNA is as long as the pieces can cover.

In your sample run:

```
pieces going in:      1,600 pieces, about 150 letters each
built DNA (output):   7,985 letters   <- this gets compared
REF:                  8,000 letters
```

It's 15 shorter because the very start had too few pieces to trust, so it was cut off.

So it takes that **7,985-letter** string and searches **24 letters at a time** to find where it sits in REF.

If there's a hole with no pieces, you get several shorter strings (called **contigs**), and each one is compared separately.

---

> **ME:** explain the whole searching ref again please in detail i dont understand at all

Here's the whole thing with one tiny example. I'll use **4-letter words** so you can see it (your code uses 24).

```
REF:     ATGGCATTCAGGA     (already known)
SAMPLE:  ATGGCACTCAGGA     (what the program built)
```

The goal is to find what's different.

## Step 1: Make an index of REF

Cut REF into every 4-letter word and write down **where** each one is. Like the index at the back of a book.

```
ATGGCATTCAGGA
ATGG              position 0
 TGGC             position 1
  GGCA            position 2
   GCAT           position 3
    CATT          position 4
     ATTC         position 5
      TTCA        position 6
       TCAG       position 7
        CAGG      position 8
         AGGA     position 9
```

A word that appears **twice** is thrown away, because you wouldn't know which spot it means.

## Step 2: Look up every word of SAMPLE

```
word     in the index?
ATGG     ✅ position 0
TGGC     ✅ position 1
GGCA     ✅ position 2
GCAC     ❌
CACT     ❌
ACTC     ❌
CTCA     ❌
TCAG     ✅ position 7
CAGG     ✅ position 8
AGGA     ✅ position 9
```

👉 **See the ❌ ones? They all contain the changed letter.** Something is different there, but we don't know what yet.

## Step 3: Pick "anchors"

Take found words that **don't overlap** and are **in the right order**:

```
SAMPLE:  [ATGG] CAC [TCAG] GA
REF:     [ATGG] CAT [TCAG] GA
         anchor      anchor
```

Anchors are the parts we're **sure** about.

## Step 4: Compare only what's between them

```
SAMPLE:  C A C
REF:     C A T
             ^
             T became C   → SUBSTITUTION
```

The leftover end (`GA`) is checked the same way. It matches.

**Report:** `SNP, position 6, T → C` (counting starts at 0).

## What if a letter is missing or added?

The gap between anchors is then a **different size**:

```
REF gap:     CAT        REF gap:     CA-T
SAMPLE gap:  CT         SAMPLE gap:  CAGT
→ A is missing (DEL)    → G is extra (INS)
```

## Why not just compare letter 1 with letter 1?

Because one missing letter shifts everything after it:

```
REF:     ATGGCATTCAGGA
SAMPLE:  ATGGATTCAGGA      <- only ONE letter missing
             ^^^^^^^^      but now everything looks wrong
```

Anchors let it **get back in line** after the gap.

**In one sentence: find the parts that are the same, and whatever is stuck between them is the mutation.**

Which step is still confusing: 1, 2, 3 or 4?

---

> **ME:** A word that appears twice is thrown away, because you wouldn't know which spot it means.???? what dat mean bro

Look at this REF. **`ATGG` is in it two times:**

```
REF:  ATGGCCTATGGAA
      ^^^^   ^^^^
      pos 0  pos 7
```

Now the program sees `ATGG` in your sample and asks: **"where does this go?"**

```
ATGG  →  position 0?
      →  position 7?
      →  🤷 no idea
```

If it guesses wrong, it compares the wrong parts and reports **fake mutations**. So it just **doesn't use `ATGG`** as an anchor.

It uses other words that appear **only once**:

```
GCCT  →  only at position 3  ✅ no doubt
```

`ATGG` isn't deleted from the DNA. It still gets compared, as part of the stuff **between** anchors.

That's also why the real words are **24 letters**: a long word almost never appears twice by accident. A short one like 4 letters does all the time.

---

> **ME:** how do we pick anchors?

Start with all the words that were **found** (the ✅ ones), then apply **2 rules**.

## Rule 1: They must be in the same order

```
word    in SAMPLE    in REF
ATGG        0            0      ✅
TGGC        1            1      ✅
GGCA        2           50      ❌ jumps far ahead, out of order
TCAG        7            7      ✅
```

Left to right in SAMPLE, the REF positions should also keep **going up**. The program keeps the **longest list that does**, so `GGCA` gets dropped. It was probably a lucky match somewhere else.

## Rule 2: They must not overlap

Go left to right. Take a word, then **skip any that share letters with it**.

```
ATGGCACTCAGGA
ATGG               ✅ take it (first one)
 TGGC              ❌ shares letters with ATGG
  GGCA             ❌ shares letters with ATGG
       TCAG        ✅ take it
        CAGG       ❌ shares letters with TCAG
         AGGA      ❌ shares letters with TCAG
```

## Result

```
[ATGG] CAC [TCAG] GA
   ↑    ↑     ↑
anchor  |   anchor
        |
   compare THIS with REF
```

In your code this is in `src/mutations.cpp`: look for the comments `longest chain` (rule 1) and `non-overlapping anchors` (rule 2).

---

> **ME:** what do u mean leftover end GA?

It's just **the letters after the last anchor**.

```
[ATGG] CAC [TCAG] GA
  ↑     ↑    ↑    ↑
anchor gap anchor LEFTOVER
```

`GA` isn't inside either anchor, so it **hasn't been checked yet**. The program compares it with what comes after the same anchor in REF:

```
REF:     [TCAG] GA
SAMPLE:  [TCAG] GA
                ^^
                same → no mutation
```

If it were different, that would be a mutation too:

```
REF:     [TCAG] GA
SAMPLE:  [TCAG] GT
                 ^
                 A became T
```

The same goes for letters **before the first anchor**. So **every letter gets checked**: inside anchors (already known to match), between them, and at both ends.

---

> **ME:** for example when u have the 24 string does the algorithm find only 2 anchors it needs or all of them at once?

**All of them at once**, not just 2. It uses as many as it can get.

```
1. find EVERY matching word     (the whole sample)
2. keep the ones in order       (rule 1)
3. keep the non-overlapping     (rule 2)
4. THEN compare every gap, one by one
```

So a long DNA looks like this:

```
[anchor] gap [anchor] gap [anchor] gap [anchor] gap [anchor]
          ↑            ↑            ↑            ↑
        check        check        check        check
```

My example had only 2 because it was **13 letters** long.

In your sample, the built DNA is **7,985 letters** and anchors are **24**, so there's room for up to about **330 anchors**. Where there's no mutation, they sit right next to each other and the gap is **empty**, so there's nothing to check:

```
[anchor][anchor][anchor] x [anchor][anchor]
                         ↑
                     mutation here
```
