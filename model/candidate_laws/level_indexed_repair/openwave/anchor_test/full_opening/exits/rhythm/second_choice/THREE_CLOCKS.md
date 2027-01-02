# Four intervals predict two purchases at 4720

**2a and 2b · OW-03 calibration, with a clock comparison for OW-26 and OW-27.** On eleven releases observer 4720 receives the same local record each time. After comparing books with other workers, it can reconstruct four intervals on an untouched copy. Their ratios predict **both** [paid answers](README.md) on fresh copies. Every member of the clock family below that respects the order on the **other 509** releases gives these answers, even with up to 3% relative error per interval.

We chose the prediction rule after seeing the eleven answers. The restriction on clock weights uses other releases. Two working clocks give both answers correctly on only **26 or 27 of 32** further cases. A timer that 4720 can read during the trial remains an experimental question.

[A local forecast at 4511](RELAY.md) · [Exact check](three_clocks.py) · [Integer bounds](clock_bounds.json) · [Chains](../../../../../../openRSI/thermal/shells/COMMON_RATES.md) · [Signed purchases](../../../../../../openRSI/thermal/shells/PAID_RETURN.md) · [Independent comparison at 4300](../../../../../../openRSI/thermal/shells/NEIGHBOUR_CLOCKS.md)

## What to read

Use bounded Level 202, opening 1477, placement zero and stock one. Clear 8,192 each at 732 and 2124 together. Release one unit at h on each fresh copy. Use A = 5170, B = 4720, C = 4300. B starts at credit 329. On the untouched copy let $a,b,c,d$ be the four successive intervals at B from credit 330 through 334. Predict the answers by

$$
 E=[17c>21d],\qquad L=[65a+6c+22d>91b].
$$

On one fresh copy give B one unit after its third new entry. E asks whether 4505 pays B at credit 333. On another give it one unit after entry seven. L asks whether 4941 pays B at credit 334. The four intervals come from the unaltered history.

| Release | Four intervals in the first joint fit below | E | L |
|---:|---|---:|---:|
| 5636 | 250, 588, 976, 938 | 0 | 0 |
| 5873 | 250, 400, 1004, 938 | 0 | 1 |
| 3142 | 250, 726, 1564, 550 | 1 | 0 |
| 6114 | 250, 400, 1468, 838 | 1 | 1 |

For example, 5873 and 6114 both give $a=250,b=400$ and answer yes on the late purchase. The third and fourth intervals reverse the early answer. The numbers are in comparison units. A common rescaling of the four intervals leaves the predictions unchanged.

## When do all three observers agree?

Use the 520 archived chains with at least two new receipts at both A and B. C receives on 505. They contain 229,132 payments including the last payment of each chain to collection. Each worker counts original receipts between two identified events. For station U let $N_j$ sum such counts over workers within j reciprocal working contacts of U, excluding the opening event and including the closing event. Exclude the initial grant and collection. The chain orders the originals. The radius specifies which books enter the sum.

Allow each station a fixed nonzero nonnegative linear combination of these counts. This gives decreasing or constant weight per receipt with increasing contact distance. After conversion to comparison units, allow each station one additive offset per release. All translated receipts must follow the recorded strict order. In the pair test alone, offsets may be chosen separately for each pair while station weights stay fixed. In the shared case, the three profiles including gains must coincide.

| Test | Minimum radius | A | B | C |
|---|---:|---|---|---|
| Pairs separately | 10 | $53N_{10}$ | $110N_1+31N_9+8N_{10}$ | $6N_4+39N_7+16N_8$ |
| Three together | 11 | $24N_{11}$ | $4N_4+N_7+12N_9+5N_{10}+3N_{11}$ | $8N_5+21N_8$ |
| Three together, shared | 17 | $N_5+N_6+5N_{17}$ | same | same |

Take release **4941** with the pair weights. A's receipt 247 precedes C's 255, C's 87 precedes B's 93, and B's 29 precedes A's 37. These numbers identify positions in this chain. The three constraints on offsets add to $0 < -426$. Every pair admits a translation. Their translations cannot describe one history together. Likewise $N_{15}$, which works for A and B, fails with C on 3142. Uniform $N_{17}$ ties where strict order is required. Uniform $N_{18}$ works.

For the proof, write $x_i$ for the accumulated reading at receipt i and $o_U$ for its station's offset. Consecutive receipts i at U and j at V require

$$o_U-o_V < x_j-x_i.$$

Sum around each simple directed cycle. Every right hand sum must be positive. This suffices. Subtract a small positive margin from every bound. Draw edges from V to U with these reduced bounds as costs. All cycle costs stay nonnegative, so shortest distances from an extra source with zero edges to all stations supply offsets. For the integer examples a quarter unit suffices since cycles have length at most three. The replay constructs offsets and checks every consecutive receipt. It rebuilds adjacency for each pair after removing the third observer.

There are 1,591 pair cycles and 1,200 joint cycles including 80 of length three. For each claimed minimum, the checker adds specified positive multiples of cycles for the next smaller radius. Every coefficient of the resulting sum is nonpositive, impossible for nonnegative weights. This also excludes every smaller radius.

## Why the two answers survive clock uncertainty

Use the [eleven matched releases](README.md#how-much-does-a-joint-reading-cost-on-the-wider-panel). Their selection includes the length of a paid book. Allow any reach and independent weights at the stations. A radius of 100 covers the patch from each station. Order constraints from just 14 releases **outside** the eleven suffice to restrict the weights. The intervals themselves come from the untouched target records.

For a test with coefficients $t$, interval vector $g=(a,b,c,d)$ and recorded sign $s$ equal to +1 for yes and −1 for no, the checker proves

$$100s\, t\cdot g - 3\sum_i |t_i| g_i > 0.$$

Each entry in the bounds file gives a positive multiplier of this expression and positive multiples of comparison cycles. The checker subtracts the scaled expression from the sum of cycles. Every coefficient of every station's weights is then nonpositive. Strict order makes the sum positive. The triangle inequality permits the four errors to vary independently. This tolerance applies to the gaps themselves. It assumes exact order and says nothing about errors in the dates of individual receipts. Both native payment priorities give the stated signs. The working examples on all 520 rule out an empty hypothesis.

**Control.** Counting only B's own receipts gives four ones and always predicts 01. It succeeds once in eleven. On the other 32 of the 43 archived releases reaching credit 335, the two joint fits in the table each score 26 complete pairs with ordinary priority and 27 with reversed priority. On 3323 they predict 10 and the purchases give 00. These misses limit the conclusion to the specified panel.

**What could separate the fits?** On 3142 let P run from credit 332 to 333 and Q from 333 to 335. All joint fits through radius 11 require $Q>P$. All shared fits through 17 require $5Q<4P$. These two certificates omit 3142 itself. The examples give $Q/P=887/782$ and $506/745$. An independent comparison of the ratio with 0.9 separates these families even with 5% relative error in each positive interval.

The four intervals link a proposed time reading to a different experiment. They do not supply a local timer, an undriven particle frequency or a phase law. The comparison uses other workers' records after the trial. If B could read these intervals locally, both answers would already be jointly accessible on this panel. The [qubit fit](DIMENSION.md) assumes the smaller instrument menu.

Run `python3 -IBS three_clocks.py` in this directory. The replay checks archive digests, regenerates the chains, reads both priorities of the purchases and verifies the inequalities with integer arithmetic.
