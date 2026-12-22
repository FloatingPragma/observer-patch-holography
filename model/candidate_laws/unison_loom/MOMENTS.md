# Does a receiver recognize a later sky?

**Yes, on all four 320-home Loom histories in a four-way test.**
The observer learns a pattern from one electric meter and picks
it out later on a second meter. No transfer addresses enter the
choice. The two-write test on 80 homes succeeds once in four.
Neither comparison identifies an individual object.

**The sky changes.** Giving a fixed pattern separate brightness
changes at every angular degree still misses the observations.
Revealing the recorded transfers predicts the change between the
two windows. One term remembers the starting loads. A second
tracks the later loads. Each registers even when the strength
of the other is unknown. There is excess scatter in the longer
series.

**How deep?** An [observer-centred reading](MOMENT_RANGE.md)
gives tests of relative distance if the two terms measure
multipoles of sources inside a ball. A common expansion remains
invisible without a reference. No surface field, gravitational
pull or particle interpretation enters the recognition test.

[Plan and follow-ups](MOMENT_PLAN.md) · [Electric reader](moment_map.py) · [Measured moments](moment_map.json)
· [Source comparison](moment_scale.py) · [Results](moment_scale.json)
· [Independent checks](test_moments.py) · [Finite implications](Moments.lean)

## Replay the skies

From the repository root with the model dependencies installed run

~~~sh
python -B -m model.candidate_laws.unison_loom.moment_map
python -B -m model.candidate_laws.unison_loom.moment_scale
python -B -m model.candidate_laws.unison_loom.moment_view loom-moments.html
~~~

The first two commands reproduce the two result files on standard
output. Open the last file locally. Choose a later reading and
switch early patterns. The [display](moment_template.html) uses
the [stored moments](moment_view.py) and an equal-area map in a
common frame. Click the clock presets on the larger histories.

## 1 · Preparation and 2b · Agreement

Reuse the [eight full deliveries](manifest.json) of randomly
initialized, settled Unison Loom. [Download the records](https://floatingpragma.ai/experiments/lss202-data.html#data-loom).
The manifest SHA-256 is
`e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902`.
Receivers 0 and 319 on L2 or 0 and 79 on L1 check the same
active commitment after delivery. Each can reconstruct the same
outward sums. The two copies count once. Each simulation is a
separate trial. A receiver needs only its own trial for the
matched score. Comparing it with the three distractors is an
external check across trials.

Labels match writes at each origin in local order. These results
are retrospective. The short histories can receive records during
delivery that were unavailable during active repair. The comparison
uses neither a global clock nor the assumption that an equal label
means equal elapsed time. The range test adds a clock separately.

## 2a · Recognition with source labels hidden

The public geometry is the supplied [round chart](../../archived_laws/unison/round_screen/geometry.py).
Take the unit vector along the sum of the three vertex directions
of each home. Use real spherical harmonics of degrees one through
six on those directions, normalized to mean square one on the round
sphere. Write Y for their 48 columns. The signed incidence D has
+1 on the lower address. For one vector e of electric readings,
the moments are $Y^T D e$. The constant column would vanish.
The frame and response do not depend on the readings.

The [archive check](journal_range.py) authenticates the packets.
The reader takes only the electric opening **average** and closing
at both endpoints. The contact codes, opening differences, loop
reports, signs, initial loads and seed are withheld from matching.
Swapping both opening words and overwriting all other private
words leaves the input unchanged. Corrupting one closing copy
breaks the check.

For L2 set $n=21$. Train on closings 1 through n. Compare with
openings $n+2$ through $2n+1$. Opening $i+1$ measures the same
signal as closing i. The two sets of signals are disjoint. Use
$n=2$ for L1. All four members of each comparison have the same
length, angular frame and seam order. No duration is a feature.

Let Q be an orthonormal basis for the columns of $D^T Y$.
For each block project the mean onto Q and multiply by
$\sqrt{n/3}$. This whitens the full covariance, including
correlations between angular degrees. Normalize each early vector
to unit length. Each entry below is its dot product with the
specified late vector. Conditional on the early vectors, the
transfers and driving differences, each score has standard error
one under the [meter law](BALANCE.md). Zero expected projection
is the reference. Scores in a row are correlated.

| Later opening on L2 | Early 6093 | Early 7093 | Early 8093 | Early 9093 |
|---|---:|---:|---:|---:|
| 6093 | **14.30** | 0.07 | −0.48 | 2.86 |
| 7093 | −4.06 | **13.12** | 0.11 | 1.43 |
| 8093 | −6.42 | 1.02 | **11.99** | −1.91 |
| 9093 | 4.66 | −3.34 | −0.62 | **15.72** |

On L1, 7092 alone selects its own template. The same-history
scores in order are −0.13, 1.88, 0.36 and −0.75. The first
opening should see zero. Its upper tails on L2 are 0.539,
0.761, 0.207 and 0.944. On L1 the fourth is **0.00087**.
Keep this discrepancy. The tests use previously studied records,
with no independent replication or correction across research
questions. The four successes estimate no general success rate.

## Could simple magnification explain the change?

The opening meter alone gives squared error 275.90 on 192
coordinates for a steady map, upper tail 0.0000685. The
[directional comparisons](moment_map.json) with the early
closing as a template are weaker. Each degree gives the interval
hull of positive k satisfying
$|B-kA|\le z\sqrt{1+k^2}$ with A and B the early and late
opening scores, $z=\Phi^{-1}(1-0.05/48)$. The 24 simultaneous
limits on L2 allow a radius ratio of one on every history with a
free common gain. They test only one direction per degree.

Now use **both** electric meters. Give every degree on every
history an arbitrary positive multiplier k. This includes any
fixed signed profile dilated about the observer with a common
brightness change and a solid harmonic response. Keep bearings
fixed. For each degree separately whiten the block averages
using the corresponding columns of $D^TY$, now with noise
variance $1.5/n$. For early and late vectors a and b the smallest
squared standardized difference over positive k has infimum

$$
\inf_k\frac{\|b-ka\|^2}{1+k^2}
=\frac{A+B-\sqrt{(A-B)^2+4\max(0,a^Tb)^2}}2,
\qquad A=a^Ta,\quad B=b^Tb.
$$

This is the smaller eigenvalue when the optimal combination
has the required signs. Otherwise an endpoint wins. Concatenate
the six orthonormal frames in S. Before differencing, the
within-block covariance is $S^TS$. Differencing with normalized
coefficients is a contraction of the two-block covariance.
For any true multipliers the resulting covariance has largest
eigenvalue at most $\|S\|^2$, below 1.018 on L2. Thus the sum
of the six minima divided by this upper bound is at most the
squared fully whitened error at the true multipliers. This
argument requires no estimate of fitted degrees of freedom.

Summed over L2 the lower bound is **261.77** against 192
degrees of freedom, upper tail at most **0.000608**.
Estimating one common noise variance from the independent
meter differences gives an F upper tail at most **0.000655**.
The largest contribution is 99.05 on 6093 alone. On L1 the
total bound is 144.19 against 192. Changing angular shape,
motion in angle or a different angular response remain possible.

## Unmask the transfers

Now reveal local tuples. Let $L_i$ be the load after label i
and $L_0$ the starting load. The [electric balance](BALANCE.md)
predicts the mean outward sum $L_i-L_0$. It telescopes through
contacts and kills every loop. Use the two signed terms
$1-L_0$ and $L_i-1$. For each late label use the 48 jointly
whitened moments of the opening at the next label. For the
competing term form its six angular vectors, one per degree,
and project them out. Stack the remaining predicted vectors
for the target and normalize to one. Project the actual late
openings onto this direction in standard errors.

| L2 | Initial predicted | Initial observed | Later predicted | Later observed |
|---|---:|---:|---:|---:|
| 6093 | 16.98 | 18.29 | 5.63 | 6.06 |
| 7093 | 14.96 | 14.13 | 5.67 | 6.04 |
| 8093 | 13.98 | 13.34 | 5.35 | 4.75 |
| 9093 | 14.91 | 16.18 | 5.98 | 5.06 |

The two columns of observed scores can be dependent. In each
test even an arbitrary real strength per label and degree of
the competing term gives zero expected projection by itself.
This reveals a memory and a changing distribution. The law
already fixes the unit response through its local gain rule.
It gives no independence to the two terms as physical bodies.

## Check the whole forecast

Use the cumulative transfer moments with unit gain. Whiten all
48 directions together. Average closing and next opening, counting
the final closing alone at twice the variance. No fit is made.

| L2 comparison | Squared error | Degrees of freedom | Upper tail |
|---|---:|---:|---:|
| Change between blocks, fixed source | 390.83 | 192 | $1.11\times10^{-15}$ |
| Change predicted from tuples | 173.30 | 192 | 0.830 |
| First 42 labels, all moments | 8,210.16 | 8,064 | 0.125 |
| All labels, all 48 moments | 17,869.31 | 17,376 | **0.00433** |
| Same moments, meter differences | 17,182.48 | 17,184 | 0.502 |
| Remaining gradient directions | 97,595.69 | 98,102 | 0.874 |
| All gradient directions together | 115,465.00 | 115,478 | 0.510 |

The full moment forecast has excess residuals, strongest on
6093. This overlaps the earlier [quadrupole check](MAXWELL.md).
The good aggregate fit across the gradient cannot erase that
discrepancy. L1 also has an individual discrepancy on 8092 for
the predicted change, upper tail 0.0046. Keep the original noise
level. The [range checks](MOMENT_RANGE.md) also use a separate
estimate from the meters themselves. A check using endpoint
gains and zonal Legendre polynomials in a different basis
reproduces the measured limits.
