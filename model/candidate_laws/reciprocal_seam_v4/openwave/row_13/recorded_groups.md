# Do the three charged groups give the same answer twice?

**After a successful record, the chance of recording exactly the same three charges and signs one sweep later lies between 1/8 and 5/8.** Shuffling the later records between independent trials gives less than .080. On the four low lines, matching records outnumber changed successful records even after accounting for the disturbance from the first reading.

[Two-record comparisons](recorded_groups.json) · [Propagation](recorded_groups.py) · [Factorization and checks](test_recorded_groups.py)

## Two real records in each simulated trial

Start with any combination or mixture of the [four low lines](low_four.md) on holders 1557806147 to 1557806862. Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, supplies the contacts and priorities. Keep all exchanges and electric writes, zero exterior and parked faces. Choose any first count on the holders' matched continuing records. Repeat after four more counts including waits.

Group the first nine seats into consecutive triples. Ask B, whether each triple has two positive colours. If so, record the three group charges from their boundary fluxes. A neutral upper U in a group gives +2/3 and a lower L gives −1/3, in units of e. There are six ordered answers j. The remaining seat holds U for a neutral nine N and L for a positive nine P. Each has three possible locations for the minority charge.

Ask T, whether B passes and all three within-group colour exchanges give even signs. The detector keeps the ordered charges and one joint yes or no. It preserves the alternatives for the weak member's location inside each triple. No individual colour names, sign failures or internal positions are copied. The first measurement consists of thirteen orthogonal projections, Tⱼ and Bⱼ−Tⱼ for each j and one failure of B. Keep that record. Advance each branch by the complete registered motion and add probabilities across records. The supplied measurements do not reset the guide.

## Why 1/8 is an exact floor

This part holds after **any** Tⱼ record in the signed colour sector. A repeated Bⱼ fixes the total charge on each side of each group boundary. Each boundary link, 2, 5 or 8 counted from zero, acts just once during a sweep. Therefore every contributing path has zero charge transfer on each such visit. Other visits cannot repair a transfer across that cut. Internal visits preserve the group membership counts and the pair signs and act unitarily within the successful sector.

* On a boundary with unequal charges, only the stay amplitude contributes. Its squared modulus is at least 1/2. In the [local formula](../../SPEC.md#the-local-comparison), the transfer is g²(sin ω/ω)² with ω ≥ g = π/4. The ratio decreases up to π, and beyond π its absolute value is at most 1/π.
* Two identical weak labels retain unit modulus. Two positives at an interior boundary can exchange colours. The three-even colour projector has [rank one](collective.md). On its unit vector the sum of the fifteen swap means is −3 by the [mean odd frequency](../../research/repair_geometry/SIGNALS.md#six-colours-without-tracking-the-original-three-pairs). Three internal means are +1. The twelve other means agree by permutations within and between pairs, which preserve the one-dimensional range. Each equals −1/2. The projected return amplitude, apart from electric phase, is (1−i)/2 − (1+i)/4. Its squared modulus is 5/8.
* The rejected colour component at that boundary cannot return this sweep. The untouched third pair remains even. [Exactly two even signs are impossible](collective.md), so both incident pairs in the rejected component are odd. One of them is the outermost pair on that side. The other interior boundary cannot change that sign, and the companion boundary cannot move charge on a returning path.

Consequently inserting the same Tⱼ projection after each layer leaves the one-sweep return amplitude unchanged. On the 27 allowed layouts, each projected boundary factor is diagonal with minimum squared modulus at least 1/2. There are three such factors, interleaved with unitary internal motion. Multiplying their lower bounds proves the claim for all coherent inputs and mixtures. The test also checks the full transfer matrix against this factorization for every tag and starting offset.

## Why 5/8 bounds the repeat probability

Every ordered tag contains both weak labels. At least one of the boundaries 2 and 5 therefore separates groups with **different** weak labels. On that boundary two identical weak labels cannot meet. Two positives give the squared return 5/8 above. For unequal charges both the original and exchanged cut have magnitude at most six in thirds. Thus the half difference δ of their squared-field costs has magnitude at most 36/216 = 1/6. With g = π/4 and ω² = g² + δ² we have g ≤ ω < π/2. The squared stay amplitude obeys

    1 − g²(sin ω/ω)² ≤ 1 − g²/[2(g² + 1/36)] < 5/8.

This mandatory boundary contributes squared operator norm at most 5/8. All other factors are contractions. Every four successive counts use each boundary once, so the conclusion holds at every clock offset.

## The cost of the first record

Let R denote a repeated Tⱼ with identical j, C two successful T readings with different answers, and L an initial Tⱼ followed by the same Bⱼ regardless of signs. All probabilities below use every attempt. For every initial count and input in the four lines the first T rate exceeds .034. One sweep later:

| Reading | Lower bound |
|---|---:|
| Pr(R) | .0058 |
| Pr(R) − Pr(C) | .0036 |
| Pr(R) − Pr(L)/2 | .00139 |

The last contrast excludes a replacement at the second reading by any classical mixture of [two independent colour determinants](collective.md), even choosing their partition and layout using the first answer. At most half would pass all three signs for any valid layout. A coherent combination of different partitions or a split that has already interacted again can escape that comparison.

After summing over **all** first records, each specified final Tⱼ has probability below .080. Thus a random independent second trial with this same measurement history cannot match the conditional 1/8 floor. Omitting the earlier measurement gives below .086 for each tag. The total T probability can rise by over .028 or fall by over .020 when the first measurement is added, depending on preparation. The stronger one-sweep repeat rate includes measurement back action. It does not establish persistence without observation.

**Longer delay control.** Wait two sweeps without a middle reading. Each of the two differences in the table can become negative for some low input. Taking an actual record every sweep instead leaves each successful branch inside the same Tⱼ range. Multiplying the conditional bounds gives probability between (1/8)ᵐ and (5/8)ᵐ of m consecutive identical repeats given a first success. After ten repeats the upper bound is below .0091, and an infinite unbroken sequence has probability zero. This concerns repeated measurements including their disturbance. It leaves later recapture, individual constituent histories and long-time binding without observation open.

## Replay

The calculation compresses each two-record score to the four initial columns. The receipt lists minimum and maximum in billionths at the four first offsets. Each choice of delay uses fresh trials. Both records in a trial are taken on the same release. Later starting sweeps only rotate the initial coefficients. After recording, the motion uses the full signed sector. The `repeat` entries cover the entire 27-dimensional range of each first success. Tag order is N then P with minority group first, middle and last. Scores could be reconstructed by the four columns and their pairwise equal sums at relative phases 1 and i. As in the [four-line test](low_four.md), allow 10⁻⁵ per unit effect including propagation and final rounding, twice this for differences. These are conditional numerical margins. The 1/8 and 5/8 bounds assume the stated projections and exact registered turns.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_recorded_groups"
~~~
