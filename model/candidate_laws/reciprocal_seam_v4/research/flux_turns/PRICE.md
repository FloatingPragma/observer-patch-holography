# How much work follows from a mobile charge?

## The two readings

Enrol a finite tree with an edge and at most three gateways per
holder. Keep the exterior fixed. For one lower among vacancies let
Vᵢ be the price of all internal fields when i reports the lower.
The other holders can recover it from the reciprocal link readings.
Park is the minimum Vᵢ with the contacts off. The experiment can
survey it by whole moves with their inverse on each path. Subtract
the same park on every bank.

* The **static** instrument measures V plus g times the sum of
  I − T over all edges. It uses separate banks, including for
  overlapping edges. The preparation filter uses that sum. This
  is an additional apparatus.
* The **scheduled** instrument measures only the active contacts
  at each matched count and the entire field. Sum the prices over
  one complete visit to every edge. This sum counts repeated
  exposures. Signed work supplied when the schedule switches is
  the change of live price at a switch, a different quantity.

Both readings concern an existing charge. Adding the same stock
energy to every parking and release leaves the excess unchanged.
Even an exact positive lower bound on this excess cannot identify
that offset.

## A sharp bound for every integer field preparation

Write D for a degree bound and q for charge in thirds. For a lower
|q| = 3. A move changes one link by ±3. On an integer link the
change in its square has absolute value at least 3. More generally
for the allowed odd charges this difference is a multiple of |q|
by a nonzero odd number. Put d = |q|/108. All Vᵢ differ by multiples
of d and adjacent values differ by at least d. The set of cheapest
seats has no internal edge. Every other seat costs at least d
above park. This argument uses a single charge among vacancies
and the tree relation between a load and its electric records.

The [sharp lower bound](floor.py) on the static excess is the
smaller root e of

    e² − ((D+1)g+d)e + gd = 0.

For d > 0 evaluation at 0, g and d gives 0 < e < min(g,d).
Keep only bonds between a cheapest seat x and a higher seat y.
All discarded kinetic terms are nonnegative. Absorb the bond
sign into the amplitude y. The [square identity](Reading.lean)
gives

    Dg |x−y|² − De |x|² + (d−e)|y|²
        = D |(g−e)x−gy|²/(g−e) ≥ 0.

Each cheapest seat occurs at least once. Each higher seat pays
at most D shares of (d−e)/D. Adding d per unit of higher
probability therefore proves the bound for every normalized input,
including mixtures. The neutral control has bound zero directly
by positivity.

A star of degree D reaches equality. Put the lower at the hub,
orient the spokes outwards and set f = −2 on every spoke. A move
out gives f = 1 on that edge. All leaves have minimum price and
the hub costs d more. Use equal leaf magnitudes with the hub
magnitude (g−e)/g times each leaf, matching the signs on each
bond. A tree permits these phases. For a colour take f = 1 and
for the upper take zero. The [independent spectra](test_floor.py)
check degrees one through three.

Start the apparatus at the hub, without supplying that eigenvector.
Apply 24 successful comparisons with Q = I − (H−park)/(2Dg+d).
The hub and the signed leaf sum span an invariant pair with the
two roots as prices. The symmetric preparation excludes the
orthogonal leaf modes. A filter failure is retained. The hub
fraction and three difference ports, with the neutral clock, give
the following readings for D = 3.

| Input | Exact minimum rounded | Filter success | Simulated 99% joint interval for the mean |
| --- | ---: | ---: | ---: |
| Lower | .00689859603 | .23005 | .0068722 to .0069299 |
| Colour | .00230970549 | .24312 | .0023026 to .0023224 |
| Upper | 0 | .25000 | 0 to .0000038 |

The energy reader uses d times the hub probability plus 2g times
the sum of the three minus probabilities. On the upper the hub
term vanishes. The conditional spectral widths are below 10⁻⁹.
The simulated banks use ten million trials per setting. The
calculation inverts the binomial tails at .01/30 on each side
of 15 probabilities and enlarges each end by 10⁻¹⁰ for numerical
rounding. The risk concerns counting under the assumed model.

## What survives on the scheduled release?

One complete sweep has total live excess at least e with D = 1,
or .01376609375 for the lower. At a given layer the active edges
are disjoint. Each active two-seat block has minimum at least
this amount above park by the same square argument. An idle seat
has nonnegative excess. Assign each holder to its first active
layer. Until then its probability stays at the release value,
since inactive sites only accumulate phases in the one-charge
sector. Summing the covered probabilities counts every initial
probability at least once. The single-edge version of the star
attains the bound. The [tests](test_floor.py) also pull every
live comparison back to the launch to check all input vectors on
two adjacent junctions.

There is no uniform positive lower bound on the **average** per
matched count in that sweep over unrestricted lengths. Take a
path of K edges in consecutive priority order. Put the lower at
the last end and use zero fields. The first K−1 layers leave it
alone at park. The last layer costs g above park. At any K the
other end of this last contact sees arrival with probability
.49969808. The average is g/K. This is a first-sweep example,
with the required continuing clock records supplied. It makes
no claim about an unlimited number of waits on a fixed archive.

## Measuring a second addition

For the [work banks](work.py) put the double one link beyond each
launch. Open it towards the next outer holder, leaving the upper
there and moving the lower onto the fork. Each approach costs
9/108 and stays fixed. All three live spokes start at zero.
Keep the internal address apparatus common on a fixed occupation
count. The cost of supplying that apparatus for a further charge
is outside this comparison.

On fresh banks measure the fraction of charged spokes and the
minus port of each T. The field is a quarter of the first fraction.
Use the literal transported doublet columns for both input slots,
including both ordered orientations. Their overlaps reduce the
transport to a signed permutation with residual below 10⁻¹⁰.
A spin singlet changes sign under the slot exchange. It therefore
cancels the extra central sign on a closed exchange. An orthogonal
product need not have a sharp price.

Use 48 successes of Q = I − H/(6g+1/4) from sharp launch. The
upper bound follows from three involutions and at most three
charged spokes. Each filter here or on a path uses a positive
contraction Q. Supply a two-output measurement with complementary
operator √(I−Q²). Both commute with H. Summing the two branches
preserves the input mean. With success probability p and retained
mean E, the rejected mean is (initial − pE)/(1−p) across all
failures. The replay records this price, the success probability
and the conditional spectral width. These supply requirements
exclude interpreting the filter as spontaneous cooling.

| Inputs | Success | Mean on spokes | Width | Addition including approach |
| --- | ---: | ---: | ---: | ---: |
| One | .048212 | .09791346 | .00033232 | .17597 to .18840 |
| Parallel | .001449 | .27759831 | .00000005 | .24846 to .27596 |
| Orthogonal | .011726 | .12704643 | .03862905 | .09801 to .12481 |
| Singlet | .022003 | .11713506 | .00016946 | .08937 to .11495 |

Subtract the one-input total for a second addition. Use two
million simulated trials per retained setting and one simultaneous
99% Hoeffding allowance over 20 binary rates. For a family of m
rates on n trials the allowance is √(log(2m/.01)/(2n)) + 10⁻¹⁰.
Intervals propagate the clock through the increasing first branch
and subtract endpoints in opposite order. Preparation yields are
calculated separately. These are counts on conditional banks.

## What persists at large separation?

Extend each arm to length L. Launch at the ends of A and B, with
zero internal fields. The [independent calculation](distance.py)
prices each edge by nine times the square of the change in lower
count beyond it, divided by 108. The parallel and singlet minima
differ by .16046330 at L = 1, .00502877 at 3 and .00000175 at 6.
At 12 their difference is below the resolution of the numerical
comparison. These are stationary minima. The filtered means above
need not coincide with them.

Taking absolute values in the parallel quadratic form can only
lower the price when every sign is removed. Thus the difference
is nonnegative. In the sparse rule a negative bond requires
crossing the B junction with odd occupancy in C. Write
r = Σ |f|/3. Both ends of such a bond have r ≥ L+1. At least
one launch arm is empty over the full L cuts, and at least one
cut is occupied in C. These bonds form a matching. The signed
perturbation has norm at most 2g, supported on this tail. Testing
the parallel form on an ordinary ground vector bounds the
difference by 2g times its tail probability.

The field is at least r/12 and a sharp launch costs 2g. Hence
that probability is at most 24g/(L+1). For a stronger estimate
write tₖ for the norm on r ≥ k. Each hop changes r by one. Project
the ordinary eigenvalue equation onto this tail. Its compressed
kinetic operator is positive and the coupling across the cut has
norm at most 6g by the maximal row and column sums. For k/12 > 2g,

    (k/12 − 2g) tₖ ≤ 6g tₖ₋₁.

Start with t₀ = 1 and also use tₖ ≤ tₖ₋₁. The [rational bound](distance.py)
uses g < 11/14 and gives a difference below 5 × 10⁻¹⁸ at L = 128.
The exchange contribution vanishes with separation on this family.

## Why a nonzero line survives

With zero initial fields a single lower moved j links from its
launch costs |j|/12 in field alone. Its exterior fixes a reference
to that launch. On a long straight path keep N = 24 seats from
an end or 2N−1 seats about an interior launch. End the box at
distance N−1. Use paths with at least N links available in every
chosen direction. For two end launches take L ≥ N on the fork
and one such box per launch.

Drop the positive bonds leaving the subspace with one lower in
each box. Inside, the price separates into path Laplacians with
hopping g and the stated linear field. Signs on these paths are
removable by endpoint phases. Outside, one box is empty. Its N
cuts give field at least N/12. Thus the lower bound is the
smaller of N/12 and the sum of the individual truncated minima.
For an upper bound take the same product spaces with zero
amplitude outside, retaining g on the diagonal at each cut.
The two box bounds apply to either spin symmetry.

The [certificate](confinement.py) brackets g by alternating sums
for 4 atan(1/5) − atan(1/239). Increasing g increases either
quadratic form. At the lower g subtract the proposed lower price
and verify all elimination pivots positive. At the upper g the
cut-diagonal matrix minus the proposed upper price has a negative
pivot following positive ones. This supplies a negative trial
direction on a leading submatrix. All signs use rational arithmetic.

| Placement | Bracket per launch | Finite filtered mean | Simulated 99% joint interval |
| --- | ---: | ---: | ---: |
| End | .13802008686 to .13802008688 | .13806472 | .13454 to .14066 |
| Interior | .17454350923 to .17454350925 | .17458779 | .17159 to .17772 |

The finite reader uses the truncated paths themselves, 48
successes with cap 4g + 23/12, and ten million simulated trials
per bank. One flag compares the field with a uniform threshold on
its range. Choose one of the two alternating matchings uniformly
and report any minus port. In one-charge space the minus projections
on disjoint bonds are orthogonal. Multiplying the rate by 4g
recovers the kinetic mean. The Hoeffding allowance covers six rates
including the neutral controls. The table distinguishes the width
of a counting interval from the deterministic bracket on the
stationary minimum. The experiment resolves confinement to the
chosen exterior. It leaves the energy of an unpinned charge
undetermined.
