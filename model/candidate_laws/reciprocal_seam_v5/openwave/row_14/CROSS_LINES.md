# Eight binary comparisons recover the missing phase information

**2a · OW-13/14/15.** The [one-holder experiment](BLIND_LINES.md)
predicts questions that leave the companion fixed. Open its contact
once and an additional eight probabilities suffice to predict any
calibrated question on the same four-line preparations, including a
later price. The price still belongs to the complete neutral experiment.

[Simulator](cross_lines.py) · [Computed probabilities](cross_lines.json) ·
[Independent checks](test_cross_lines.py)

## A common release origin

**2b.** Use the [same registered World guide](../baryons/GUIDE.md),
Level 202 job `20261216-v5-r13952-02`, shot 0. The receipt pins
the manifest. Supply matched fresh copies on the four
[lines](LINE_CLOCKS.md) in order N₀,N₁,P₀,P₁, retaining coherent
electric registers and the common primary tape. Both sectors have
the same ten-stock inventory. No arm label may be copied. Keep
isolation, zero exterior, parked shortcut and faces. The preparation,
detectors and opening are supplied follow-ups.

On separate copies retain the original nine seat-5 bins. For
each extra setting, skip those questions. Count 0, 8, …, 56 parked
sweeps from the same reproducible origin, including all waits.
Then 1557806850 asks across its two contacts in order.

1. After B of the next sweep, is $E_7=3$ toward this home from
   1557806851? Apply that projection. It retains both 54 and 45 on
   the last two seats without distinguishing them.
2. At C include contact 8 to 1557806862 once. Is the outgoing
   $E_8=3$? Count both yes per launch, with every refusal scoring zero.

This is the [balanced visit](BALANCED_VISIT.md) on a coherent
input. The two paths can end with identical labels and fields.
There is no hand replacement of a charge. A first-cut decision
changes the subsequent release. The calculation applies it before
propagating, without normalizing the retained vector.

## Why eight

Write $X$ for the matrix of all 17 effects on the 16 real coordinates
of a four-line density matrix. The first nine determine eight
coordinates, including the trace, and ignore the complex two-by-two
block between arms. An arbitrary small variation of that block around
the uniform mixture is allowed. Each extra binary probability fixes
at most one real coordinate. This proves necessity for full recovery
with this starting reader and one additional scalar per setting.

If $z_j$ is the parked sweep multiplier, a cross entry of the joint
effect at delay $n$ is its initial value times $(\bar z_i z_j)^n$.
All four initial magnitudes exceed .00729. The eight sine and cosine
columns have least singular value .62176. The actual cross block
including amplitudes has minimum .00911 and the complete matrix
exceeds .0074. These are numerical checks with the line residuals
of the original calibration. An entry perturbation of .0001 has
operator norm below .00165. Dropping any extra row loses rank.
The spacing was chosen in analysis. Arbitrary phase conventions
cancel in the forecast $YX^+$ for a calibrated target $Y$. A random
relative launch phase between copies changes the ensemble.

## Held sweep 3

Compare $(1,i,s,-is)/2$ for $s=+1,-1$. The launches use the
within-pair phase convention of the local clock test. For reproducibility
the first component of magnitude above .01 of each arm's first line
is positive real. This relative preparation is supplied. All nine
initial bins agree between launches. At the withheld setting the
first yes rate is .104391 on both and the joint rate with 8 parked
is .062236. Opening 8 gives **.055046 versus .049357**. The
later price contributions per launch are **.511815 versus .510206**
radians. Direct propagation agrees with all four forecasts. Copying
$E_8$ just before opening erases the joint difference.

For the price, omit the final cut question on fresh copies, close 8
after C, finish D and score the next parked sweep as in
[the local measurement](BLIND_LINES.md), counting zero on guard
failure. Include all squared cuts and the supplied odd analysers.
With total variation $10^{-5}$ on the nine bins and absolute error
$10^{-5}$ on each additional probability, the propagated errors are
below .000032 on rates and .00015 on this price. Multiply the common
bound by the score range on the first nine entries plus the absolute
sum on the other eight. These are requirements including input
calibration, with held measurement error additional.

The [invisible support failure](BLIND_LINES.md#leakage-and-sampling)
of the original reader motivates testing support independently.
The recovery assumes it. This compares coherent preparations inside
one inventory. An extra charge price on the nine with its opposite
on the companion still cancels, leaving isolated rest masses open.

Replay from the repository root with
`python -m model.candidate_laws.reciprocal_seam_v5.openwave.row_14.cross_lines`
and pytest on `test_cross_lines.py`.
