# How many local notebooks recover the whole interior?

On each of 20 bounded Level 202 openings the inside of a contact cut contains 20, 35 or 55 homes. To distinguish everything that the original interior books distinguish on the 16 preparations, the same **7, 6 or 4 observers**, respectively, suffice across all openings. Those panel sizes are minimal among fixed subsets of the original interior homes. These are retrospective results on seeds 1500, 1502, 1507, 1508 and 1510–1525, comparing histories within each seed.

| Contact depth | Interior homes | One minimal panel | Distinct interior records per opening |
|---|---:|---|---:|
| 3 | 20 | 3, 7, 8, 9, 18, 19, 31 | 6–16 |
| 4 | 35 | 0, 2, 6, 7, 20, 34 | 8–16 |
| 5 | 55 | 1, 3, 9, 17 | 8–16 |

At each opening and cut the reader compares all 120 pairs. Two panel tuples agree exactly when **every** original interior notebook agrees. The panel uses each home’s complete ordered fresh pages from the original clearing. It requires access to those pages. There is no pooled clock or measured delivery of the complete tuple to one reader. On the original four openings, the smaller panels (0,9,18,19,31), (0,2,6) and (0,2,6) sufficed. Those fail on 3, 6 and 6 of the subsequent 16 openings. [Four original openings](parity/README.md) · [Sixteen subsequent openings](parity/fresh/README.md)

## Why one fewer observer fails

Each example gives the **entire set** of interior homes whose books differ between two preparations. A sufficient panel must contain a member of that set. For each depth the listed sets are disjoint, so the count of examples is a lower bound. The panels above attain it. A preparation label is mask/donor. Bits of the mask fund 9, 4 and 6, in that order. The donor is 0 or 3.

| Depth 3 | Depth 4 | Depth 5 |
|---|---|---|
| {3} · 1520 · 3/0 ↔ 5/0 | {2} · 1510 · 5/0 ↔ 7/0 | {1} · 1518 · 0/3 ↔ 2/3 |
| {9} · 1502 · 0/0 ↔ 1/0 | {6} · 1507 · 4/0 ↔ 6/0 | {0,3} · 1507 · 0/0 ↔ 0/3 |
| {18} · 1507 · 1/0 ↔ 5/0 | {20} · 1513 · 4/3 ↔ 6/3 | {2,9,11} · 1502 · 0/0 ↔ 1/0 |
| {19} · 1500 · 2/0 ↔ 4/0 | {34} · 1515 · 1/0 ↔ 3/0 | {6,17,53} · 1525 · 0/0 ↔ 4/0 |
| {31} · 1508 · 3/0 ↔ 5/0 | {0,3} · 1507 · 0/0 ↔ 0/3 | — |
| {8,23} · 1511 · 1/0 ↔ 3/0 | {7,16,33,52} · 1518 · 0/0 ↔ 2/0 | — |
| {7,16,33} · 1518 · 0/0 ↔ 2/0 | — | — |

## What observer 4 adds

Home 4 lies outside all three cuts. Following the original clearance, it receives two marked answers reporting the options at 4 and 6 on its own local pages. For every fixed panel record the number $d$ of distinct answers actually delivered to 4 equals the number of distinct **original exterior** journal tuples compatible with that interior. Together the panel and 4 distinguish all sixteen preparations on each opening. [Exterior apparatus and controls](exterior/README.md)

| Depth | Original interior classes across the 20 openings | Classes with exactly 1 / 2 / 3 / 4 exterior completions |
|---|---:|---:|
| 3 | 256 | 205 / 42 / 5 / 4 |
| 4 | 304 | 288 / 16 / 0 / 0 |
| 5 | 308 | 296 / 12 / 0 / 0 |

At uniform exposure there are 16 equally weighted joint histories on each opening. A class of width $d$ has probability $d/16$. The panel's entropy is $S=-\sum(d/16)\ln(d/16)$ and the mean log count of answers at 4 is $K=\sum(d/16)\ln d$, summing once per class. Thus $S+K=\ln16$. At depth 3 on 1502 the six classes have widths 4,4,2,2,2,2, so $S=5\ln2/2$ and $K=3\ln2/2$. The reader also recovers the previously counted donor and parity slopes on every opening and cut. This is the stock of the enrolled histories. A physical volume, an area calibration and a gravity response require their own measurements.

**If the goal is only to identify the preparation with 4’s help, two interior notebooks suffice.** At clearance the signed counts of 0 and 9 report whether they were funded. Since exactly one of 0 and 3 was funded, these two answers and 4's two delivered answers identify the four grant choices. No single interior home plus 4's marked answer distinguishes all 16 settings on every tested opening. This smaller panel uses exterior information and does not by itself recover the original whole-interior partition.

Run `python3 -ISB witnesses.py` for the lower-bound examples and failed transfers. Add `--json` for all 60 completion histograms, exact entropy, openness and slope readings, and the first missed pair for every failed original panel. [Reader](witnesses.py)
