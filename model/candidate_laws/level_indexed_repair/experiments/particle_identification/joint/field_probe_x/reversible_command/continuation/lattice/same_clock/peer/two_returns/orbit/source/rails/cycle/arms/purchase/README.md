# A price measurement of the relative phase

**2a and 2b · Level-indexed repair v0.1 · Level 2 and bounded Level 202.** P's first two agreement counts predict how often H can save zero, one or two grants on a fixed job. **The mean saving is one at every phase. The variance gives the agreement fraction.** One price comparison also predicts a later difference between two clock marks at P, on all 512 tested cuts.

[Native purchases](prices.json.gz) · [Acquisition](acquire.py) · [Independent replay](read.py) · [Original records](../one_unit.json.gz)

## An example at H

Use the [same two branches C and D at H](../SINGLE.md), with C initially two positions ahead. Give one unit near C after exchange 64. After exchange 128 give one more near C or one outside D. Compare eight cuts immediately after H completes its triple of payments in exchanges 143 through 150. Each triple pays P, C and D once. These ordinals belong to H's book.

On a disposable copy, stop both buyers and let C and D and their outer stations spend all available surplus. Make three separate purchases from this point. For the **blank** H pays its neighbours 1,026 times with all replies held. Add a fresh unit only when another payment would otherwise be impossible. For the **outer test**, first give four units to each outer station and let both branches clear again. For the **near control**, give the same four units to each near station instead. Hold all replies during H's job in every case.

At cut 145 both preparations cost **181** fresh units in the blank. On the bounded patch H at slot 3 reads **180** on the outer test after a second grant near C and **181** after the grant outside D. Across the eight cuts, blank minus outer gives

| Second grant | Grants saved, in order | Agreement fraction predicted by P |
|---|---|---|
| Near C | 1 1 1 1 1 1 1 1 | 0/8 |
| Outside D | 2 0 0 2 0 2 0 2 | 8/8 |

The same pattern occurs on both placements and both orientations. The test is a new intervention on copies. H counts grants and completes the payments. The live signal continues without the test payments.

## Why the work reading follows

Call one added near unit $A$ and one added outer unit $B$, clearing the branch after the additions. Clearance terminates because every three issues at either station send at least one unit to the collector. The number of issues at each station is independent of the order of available payments. Otherwise, compare with a completed clearance and consider the first issue that would exceed its count there. The station has received no more inputs than in the completed clearance and already made as many issues. It has no surplus to pay. This also permits admitting all inputs before clearance.

Three near units pay H once, the collector once and the outer station once, returning the near door to its starting point. Three outer units pay the near station once and the collector twice. Thus $A^3$ acts on the doors as $B$ with one additional H receipt, and $B^3$ acts as $A$ with none. Consequently **$A^4$ and $B^4$ both act as $AB$**, with one extra receipt at H for $A^4$. The near control therefore saves exactly two more grants than the outer test and leaves identical branch doors. The replay checks both facts on every cut.

Starting with both doors pointing inward, eight successive isolated $A$ inputs give H the reply word **10100100** and restore both doors in either orientation. Each input spends one unit, following each transfer until it exits. On a branch with $j$ buyer inputs and $m,n$ additional near and outer units the cleared position is $p=j+m+3n\bmod 8$. Write $S(p)$ for the sum of four bits starting at position $p$ of the cyclic word, numbered from zero, minus one. This is the H saving from $B^4$. Therefore the two-branch saving is

$$W=S(p_C)+S(p_D).$$

Each bit is high four times per eight cuts. If the agreement count is $M$, zero and two each occur $M/2$ times, one occurs $8-M$ times and the variance over all eight positions is $M/8$. P uses [two prior counts](../SINGLE.md#a-prediction-across-perspectives) to infer the starting lead. The two grants then change it by $+2$ or $-2$. The predicted work histograms agree in all 64 cases. Switching the destination changes the histogram in 24 of 32 matched comparisons.

## A later reading at P

Let $r_i$ be H's credit delivered on P's direct receipt $i$ from H. The [ordinary reply words](../COUNTS.md#eight-exchanges) are **10100100** and **10010100**. Starting the second word three places later gives the first. Hence on the measured periodic windows, with $i=j+1$ on orientation one and $i=j+4$ on orientation two,

$$r_{i+4}-r_i=6+W.$$

The six counts are four P inputs plus one reply from each branch before counting the two bits. The replay compares against P's later marks on the undisturbed records. The alignment is retrospective. No price report is sent to P during the test.

The control separates an observable phase response from a proposed energy scale. The same branch timing after clearance can cost different amounts, while different phase distributions can have the same mean work. The result establishes a work measurement conditional on this supplied task. It leaves the energy of an unforced excitation open.

Run `python3 -IBS read.py` here to replay the free records through settlement, the cuts and all 1,536 purchases. With the reference native dependencies, `python3 -IBu acquire.py` repeats the openings through the cuts in both service traversals and checks the archive.
