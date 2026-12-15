# What is the cheapest separated reading if the quartets choose their own shapes?

**Between .376588 and .379430** in mean price on the uniform terminal
survey. The lower bound allows arbitrary translations, phases, widths,
correlations and upper placements. The upper bound still works with
236 certain vacancies and for every superposition of the two incoming
N lines. Keeping the same charge probabilities but preparing symmetric
colours gives **below .347230**. The cost depends on a comparison of
the three colours that the charge record alone misses.

[Integer certificate](shape_floor.json) · [Calculation](shape_floor.py) ·
[Independent check](test_shape_floor.py) · [Moving test](mobile_threshold.md)

## 2a · Which trials count?

Use the Level 202 radius 7,904 [path](neutral_reach.md) from release
`20261203-electric-seams-v1`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
These are calculated follow-ups. Park 1557807087 with its upper on N.
Keep the fixed exterior, parked faces and live reciprocal writes.
Use the 456 mobile places numbered from 1557807085 to 1557806862.
Release before A. Holders count continuing records including waits.

At one chosen stop record the eight charged places in order. Require
the first and last four each to contain three positives and one lower,
with the positives passing their [alternating comparison](singlet_cuts.md).
Keep colours coherent for that test. Require a zero-charge place between
groups and neither endpoint occupied by charge. The upper can be anywhere
among the neutral places. Require certainty in the ideal test. There is
no selection of successful trials for the price measurement.

On separate matched copies at that same stop, choose A…G uniformly,
pay to switch without letting another visit elapse, and measure the
[total active price](floating_split.md) in radians per continuing record.
Each edge is served once among these choices. The mean operator is the
sum of all squared cuts divided by 108 plus γ=π/28 times the sum of
I−Swap over all mobile links. This is an average of alternative terminal
settings on one preparation. A sweep changes the preparation during the
seven visits and generally gives a different answer.

## 1 · A lower bound independent of shape

At each charged layout take the norm of its amplitude vector including
the upper and any reference. A charge hopping into a neutral place or
exchanging with a different charge contributes at least γ times the
squared difference of the two norms, by Cauchy–Schwarz. Use zero for
a missing layout. A neighbouring positive pair within either triple
costs exactly 2γ times its weight by alternation. Remaining neutral
exchanges are nonnegative. The electric squares add by quartet because
each quartet screens itself.

Extend the layout amplitudes by zero to two separate infinite paths,
one for each quartet. Every allowed hop is present there. A hop that
would close the gap or reach a forbidden endpoint still pays its full
diagonal. This uses the empty charged guards and the gap. Thus a
one-quartet lower bound applies twice, even on correlated preparations.

For one quartet record its three positive integer spacings and the rank
of the lower. Fold over translations by again taking norms. Each allowed
edge pairs translations bijectively, possibly shifted by one. The same
squared-difference bound survives. For span above 24 the electric cost
alone is at least 25/108 since every internal cut is nonzero. Drop the
nonnegative differences across that threshold. On the remaining 8,096
shapes let b be the sum of squared cuts, J the symmetric hop adjacency,
and d its degree plus twice the number of touching positive pairs.
Use γ₋=.112199 < γ. The deterministic positive integer vector u satisfies
the following inequalities component by component.

    (b/108 + γ₋ d − .188294) u ≥ γ₋ J u

The [check](test_shape_floor.py) reconstructs every row by swapping
neighbouring letters on a padded word. The inequalities certify the
floor since on every edge ij,

    2 xᵢ xⱼ ≤ xᵢ² uⱼ/uᵢ + xⱼ² uᵢ/uⱼ.

This proof applies at any stop where the division is certain. For
failure probability e a conservative bound is .376588(1−e)−8γ√e.
Only four kinds of hop cross from success to failure. The first or
last charge can hit an endpoint, or either inner edge can close the
gap. All internal exchanges preserve the sign spaces and inventory.
Each of these four maps is injective on its source layouts, with an
isometry on the unread letters. Thus the off-diagonal block has norm
at most 4γ and the failure diagonal is nonnegative. Even at .0001
failure the mean must exceed .3675 before price errors.

## 2a · Upper test and withheld colour control

Use u normalized in each group. Restore both end hops at span 24.
With γ rounded **up** to .112200 the resulting one-group mean is below
.188296 before translation cost. Use the following disjoint supports.

| Places | Preparation |
|---|---|
| 1…69 | one upper packet |
| 71…151 | left quartet, first charged address in 71…127 |
| 152…387 | 236 vacancies from 1557806327 through 1557804756 |
| 388…454 | right quartet, first charged address in 388…430 |

Multiply each shape amplitude by a normalized sine wave of the first
address on its L allowed places, with zero just outside. Use mode 1
on the right and modes 1 and 2 as the two alternative columns on the
left. For mode n the neighbour overlap is cos(nπ/(L+1)). Only hops
of the first member change that address. The sum of products of shape
amplitudes over rightward first-member hops is at most one by
Cauchy–Schwarz. The increase is therefore at most
2γ(1−cos(nπ/(L+1))). This bound with n=2 covers **all** left-column
superpositions because the two directions enter as a symmetric
nearest-neighbour matrix diagonal in these modes.

On the upper interval combine modes 1 and 2 as in the [moving
test](mobile_threshold.md), choosing the mode-1 coefficient to give
squared amplitude sum two. Its entire exchange cost has the same bound
with n=2. Including every guard link the total is below

    .376592 + 10 × .112200 × (4/70² + 4/58² + 1/44²) < .379430.

The two orthogonal columns have the incoming [K probabilities](free_sector.md).
Each K projection preserves the charged addresses and acts on the
same upper packet for both columns, so within either projected sector
the columns are still orthogonal with the same norms as the input pair.
The input and output charged supports are disjoint. The same supplied
two-column reflection as in the moving test therefore prepares the
whole pair. The upper bound needs neither input identification nor
a claim of spontaneous separation.

For a held-out control keep the charged amplitudes and one of each
colour per triple. Prepare symmetric sums instead of alternating ones.
This independent preparation changes the adjacent positive exchange
sign and leaves every other term unchanged. The integer sums give a
discount above .016100 per quartet. The colour control violates the
alternating floor even allowing .006 error per price. It need not be
reachable by the free evolution of the original colour preparation.

## What this means for binding

Under the [conserving supplier convention](paid_breakup.md), subtract
the incoming A reading h to obtain the total mean loss through the
terminal switch. For the specified reflection, .873 < h < .928 and
the [same .006 allowance](mobile_threshold.md) leave more than .487
recovered in the mean. The ideal floor is narrower than that apparatus
allowance. It bounds the separated reading even if the shape is unknown.
It does not compare two freely selected minima. The incoming pair can
carry preparation work. End-bound groups, divisions without a gap,
other inventories, free production, sustained flight, the largest
intermediate debit and a physical rest-energy calibration remain open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.shape_floor"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_shape_floor"
~~~
