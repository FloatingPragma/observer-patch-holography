# Can three neighbors find a positive spatial transfer?

**2a · Bounded Level 202, seed 1486.** On the complete [last-payment panel](FOREST.md), let each worker read its own last payment and those of its two neighbors. **No nonconstant common rule for these three directions passes both reflection tests on all observed words.** This holds for any number of possible answers. It leaves the positive transfer with [fixed ends](FOREST.md#which-comparisons-have-positive-transfer) intact.

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=neighbor-reflection) · [Reader](neighborhood.py) · [Discharges](stops.json.gz) · [First pace](shift59.json.gz) · [Second pace](shift83.json.gz)

## A test with three comparisons

Use the cyclic order 8, 21, 38, 23, 10, 3. Stop the two sponsors on separate copies at 8's receipts 24 through 27 from 19 and complete the first discharge. For each worker distinguish a last payment to the next worker (R), the preceding one (L) or outside (O). The [counting proof](FOREST.md#why-there-are-exactly-320-possibilities) gives 320 lists with equal counts across 80 openings and four cuts. Both priorities at both paces reproduce this panel. The counts are invariant under rotation.

A simple detector compares neighbors. Write one when exactly one of them reads R. With the orientations fixed, repeat on the next pair. Using four consecutive workers gives three bits. In the 110 cases with a middle one, the two outside bits give

| First / last | 0 | 1 |
|---|---:|---:|
| 0 | 32 | 31 |
| 1 | 31 | 16 |

Given the middle one, each side reads one 47 times. Site reflection positivity requires **at least 21 joint ones** since the expected count is bounded below by $47^2/110$. Only 16 occur. Comparing L instead gives the same table.

These are the only two nonconstant binary rules on a neighboring pair, apart from exchanging zero and one, that pass the initial tests on two-point products below. They pass even though the conditional comparison fails.

## A rule that needs all six readings in this test

Read a triple in the stated order. Write one for

```
LLL LLR LOL LOO LRO OLO OLR OOL OOR ORO ROL ROO
```

and zero otherwise. Move the center one worker at a time. This rule was found by inspecting the panel. Each of the reflection matrices for three, four and five consecutive answers passes. For the six answers compare the first three with the last three read backwards.

| First / reversed last | 001 | 100 |
|---|---:|---:|
| 001 | 3 | 5 |
| 100 | 5 | 3 |

The product of the scores +1 for 001, −1 for 100 and zero otherwise sums to **−4**. Gap reflection positivity requires a nonnegative sum.

## Why the check covers every local rule

The test asks for a stationary positive self-adjoint transfer for joint readings with the **same scalar** on reflection. The worker order is reversed when matching words. We keep the recorded bit at each worker unchanged. For a stationary reversible positive Markov transfer, conditioning on a middle state makes the two sides independent with the same conditional score. The average product is a square averaged with positive weights, also when restricting the middle reading. Across a gap the product is a quadratic form of the positive transfer. The corresponding site and gap tests also apply directly to a reflection-positive field of readings.

For the first screen let $C_d$ be the centered product averaged at separation $d$. Use $C_0,\ldots,C_3\ge0$, $C_0C_2\ge C_1^2$ and $C_1C_3\ge C_2^2$. These follow from the two-by-two site and gap forms. Then count half-words on each side, reversing one side. For odd length use separate matrices for each middle bit. Require symmetry and positive semidefiniteness of each matrix. The reader uses integer elimination.

| Rules surviving each step | Two workers | Three workers |
|---|---:|---:|
| All binary rules up to complement | 127 | 1,048,575 |
| Initial product tests | 2 | 35,291 |
| Three readings | 0 | 7,087 |
| Four readings | 0 | 199 |
| Five readings | 0 | 2 |
| Six readings | 0 | 0 |

There are eight allowed pairs and 21 triples. Fix one word's answer to zero and exclude the constant rule. This gives the first line. A nonconstant reading with more answers could always be reduced to a nonconstant bit. If every reflected product passed before grouping, it would still pass for every function of that bit. This extends the exclusion to any deterministic local alphabet. It concerns full joint predictions. Fitting just the autocorrelation of a real-valued reading does not require passing the tests after regrouping.

The six-reading example has $320^2(C_0,C_1,C_2,C_3)=(24700,3900,1020,380)$. A single undamped cosine fitted to the first two predicts a negative $C_2$. A single exponential predicts $C_1^2/C_0$, below the observed value. More general dynamics remain open. This is a spatial comparison, with no time, mass or dispersion calibration.

The counting argument also survives adding any **common** extra supply vector to all 320 cases before completing the discharge, provided the same starting doors, full service and final reserves hold. This translates all 320 distinct residues by one fixed vector. The archive checks the original cuts. Unequal weights, history-dependent variations of supply, larger neighborhoods, other records and readings that transform on reflection are outside this result.

Run `python3 -IBS neighborhood.py` here.
