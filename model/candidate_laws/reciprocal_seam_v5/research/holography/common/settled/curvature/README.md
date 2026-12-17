# Does a remote home predict the later volume of a causal diamond?

**2b · Common history.** Two crossed diamonds at each of 24 ordered sightlines
admit an exact positive-curvature interpretation. Add one early consultation
and keep the last crossed diamond out of the fit. Every fit in 3+1 de Sitter
or flat spacetime then predicts fewer than **87.2 billion** units at that last
comparison. Each measurement requires more than **97.6 billion**, with a
separate 5% allowance at every reading. This excludes the stated calibration
of owner and version counts to four-volume. A different population, ordered
pairs at one owner, fails even the required direction of change.
Neither result selects expansion or rules it out with an independent
volume instrument.

[Measurements and forecasts](predictions.json) · [All delay histograms](intervals.npz)
· [Archive reader](count.py) · [Exact bounds](forecast.py) · [Controls](test_forecast.py)

## What the observers compare

Use the completed [v5 pass](../../../../../SPEC.md), release
20261216-recorded-seam-v5, job 20261216-v5-r13952-02, seed 2026120202,
shot 0. The [Level 202 manifest](../../../../../cloud/receipts/level202-r13952/manifest.json)
has SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
These are the seven first-delivery histories on the enrolled comparison
domain. No assumption that all residual repairs settled enters the test.

Take each ordered direction between the four observers at offsets
1597151118 (observer 0), 1597151106, 1597151113, 1597151119 and the three
at 1565594273 (B), 1565594275, 1565594284. At receiver i use the first
local mark D carrying the home record Y of j. Compare two dependency
diamonds ending at i's mark D+q. The crossed diamond starts at Y. The local
one starts at i(D). No joint time zero or duration per mark is needed.

| B home to observer 0, D = 3728 | Crossed owner and version count X | Local count L |
|---:|---:|---:|
| q = 1 | 1,045,092 | 2 |
| 8 | 7,068,325 | 78 |
| 128 | 194,400,801 | 243,531 |
| 6400 | 102,771,909,275 | 31,811,566,651 |

The [seven-way join](../../../receivers/stream.py) matches 152,773,440
distinct origins by name, including the original load check. The joined
file has [verified digest](../../../receivers/assess.py)
`3a599b0734dccb36c7b883f4596f3f28225eeebbaa343ae7e8cdcb4375cf5387`.
For each origin x take the two first-receipt versions a and b at i and j.
In an interval j(0) to i(n) the owner x contributes versions b through n−a,
hence w = max(0,n+1−a−b) events and w(w−1)/2 ordered strict pairs.
Use n = D+q for X. Retention and mutual consultations at the previous
version give the dependency thresholds by shortest paths, as in
[the shell theorem](../../../../../../../../Lean/Geometry/ObserverReceiptShells.lean)
and [the local version proof](../../../clocks/README.md#can-interval-counts-calibrate-proper-time).
The shifted local interval uses a=b and n=q. Productive depth at i through
D+q guarantees the needed depth D+q−a at x. Histogram rows include i=j.

For n at most 10235 every contributing x has both a and b at most
floor((n+D)/2) by the triangle inequality. Add the smaller distance from
either endpoint to any third receiver. The result is below every protected
stop, checked for all 28 rows. Thus the seven-way join contains every
contributor. The tests compare the local sums against independent public
histograms and re-sum the crossed diamonds with integer multiplicities.

## An invariant with unknown light delay

Assume Y can causally influence i(D). It may have reached i earlier.
Take i to be a timelike geodesic within one normal region containing the
diamonds. The source needs no trajectory. For each sightline separately
try a single positive gain g taking both kinds of count, crossed and local,
to proper four-volume. Write X,L for the corresponding volumes divided by
g, each within 5% of its own count. This last hypothesis is the population
calibration required by the [source-count clock](../../../../../../../../paper/tex_fragments/SOURCE_COUNT_CLOCK.tex)
and its [finite bounds](../../../../../../../../Lean/Time/SourceCountClock.lean).

In de Sitter with curvature H², let Z = cosh(HT) for an endpoint interval
of proper length T. The [diamond volume formula](../../../clocks/README.md#can-interval-counts-calibrate-proper-time)
gives, for either reading V in count units,

\[
 cV=G(Z)=\log(1+A)-A/(1+A),\quad A=(Z-1)/2,\quad c=3H^4 g/(4\pi).
\]

G increases strictly for Z > 1. For proper duration t on i from D write
u=Ht, so the local Z is cosh u. The de Sitter hyperboloid has
i(t) = i(0) cosh u + i'(0) sinh u/H, using D as this line's origin.
Taking its ambient product with the same event Y gives

\[
 Z_X = B\cosh u + J\sinh u,\qquad B\ge1,\quad J\ge0.
\]

Here B is the invariant at D, J is the initial rate in u. This allows
an arbitrary initial causal interval, including a null one. Thus

\[
 W=\frac{Z_X/Z_L-1}{2\sqrt{2c}},\qquad
 U=\frac{\tanh u}{2(2c)^{1/4}}
\]

must lie on one line of nonnegative intercept and slope. At c=0 these
reduce to W = √X−√L and U = L to the one-quarter power. The same line
condition follows directly in flat spacetime by expanding the squared
timelike interval to Y and using volume πT⁴/24. All spacings of i's
proper clock remain free.

### What two measurements would allow

Set B=1. The required J at a single mark is
(Z_X−Z_L)/sinh u. At q=8 it exceeds that at 128 for sufficiently small
positive c, by the ratios W/U below. For large c it is smaller, since
log J divided by c tends to X−L and the measured gap at 128 is greater.
Continuity gives a positive solution on every direction, with the same
J at both marks. This is physically realizable for this subset. Choose a
null source at D's past light cone with affine distance J/H, and assign
the ordered durations given by the two local volumes. This fixes only a
curvature and gain combination on the pair. The tests also solve these
two equations numerically.

### A forecast with the earlier reading and an unused crossed diamond

Split at c* = 7 × 10⁻¹¹. In the low range use

\[
 h=\sqrt{2cV}\le A\le h/(1-h)\quad(h<1)
\]

by integrating A/(1+A)² from zero. For count bounds V⁻,V⁺ put
f(V)=√(2c* V⁺). All denominators below are positive on the first three
comparisons. Substitution gives the uniform bounds

\[
 (\sqrt{X^-}-\sqrt{L^+}/(1-f(L)))\frac{1-f(L)}{1+f(L)}
 \le W\le \sqrt{X^+}/(1-f(X))-\sqrt{L^-},
\]
\[
 (L^-)^{1/4}\frac{1-f(L)}{1+f(L)}\le U\le
 (L^+)^{1/4}/(1-f(L)).
\]

For every direction even the lowest allowed slope from 1 to 8 exceeds
the upper bound W(128)/U(128) imposed by a nonnegative intercept.
On B to observer 0 these bounds are 829.823 and 771.210. Thus the full
first three observations require c above the split.

For larger c, the line relation implies

\[
 e^{c(X_4-L_4)}\le\frac{1+Z_{X_4}}{1+Z_{L_4}}
 \le\frac{Z_{X_4}}{Z_{L_4}}\le B+J
 \le\frac{Z_{X_3}}{\sinh u_3}
 \le\frac{e^{1+cX_3}}{(2cL_3)^{1/4}} .
\]

Indices 3 and 4 mean q = 128 and 6400. The first two bounds apply for
X₄ ≥ L₄, with a smaller X₄ automatically below forecast. They use
1+A = exp(cV+A/(1+A)). The last uses A ≥ √(2cL) with no upper restriction.
The first 26 terms of exp(11) suffice to prove 2c* L₃ > exp(−11).
Consequently

\[
 X_4 \le L_4^+ + X_3^+ + 15/(4c_*).
\]

On B to observer 0 this gives at most 87,177,694,397. The unused reading
requires at least 97,633,313,811. The forecast withholds the last crossed
sum from its arithmetic. The selected indices are retrospective and the
directions share data.

### Control with a different population

Apply the same volume hypothesis to same-owner strict pairs. In both flat
and de Sitter geometry K = (√X−√L)/L^(1/4) must be nonincreasing. In flat
space this follows from the nonnegative intercept. In de Sitter put
F=√G and w=(Z−1)/(Z+1). Then (Z+1)F'(Z) = w/(2√G) decreases because
G/w² is the increasing series sum of w^(n−2)/n for n ≥ 2.
Write τ=tanh(u/2). Up to a positive constant K is
(F(Z_X)−F(Z_L))/G(Z_L)^(1/4). Obtain this difference by first integrating
the derivative in B from 1 at J=0, then integrating in J from zero.
After extracting (Z+1)F'(Z) and τ/G(Z_L)^(1/4), both decreasing, the
remaining factors are respectively

\[
 \frac{(\tau+1/\tau)/2}{1+(B-1)(1+\tau^2)/2},\qquad
 \frac{1}{1+(B-1)(1+\tau^2)/2+J\tau}.
\]

Both are nonincreasing. At q=8 every pair-based K is below 1620.
At 128 every K exceeds 1850 with the same 5% errors. This rules out the
pair calibration on all directions, even though it improves local scaling
at observer 0. The tests recover the held readings for synthetic null and
timelike de Sitter examples and a flat control.

**Remaining comparison.** The archived dependencies fix the populations.
A physical interpretation still needs an independent volume density on
these intervals, a geodesic reference and a causal interpretation of
delivery. A compatible curvature would require an additional absolute
calibration to separate H from g. Establishing expansion would also
require relative motion or clock stretch of identified observers.

## Replay

From the repository root with NumPy and pytest installed, run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.curvature
python3 -B -W error -m "$m.forecast"
python3 -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_forecast"
~~~

To regenerate the compressed histograms with the verified joined file
on the mounted archive, run `python3 -B -m "$m.count"` first.
