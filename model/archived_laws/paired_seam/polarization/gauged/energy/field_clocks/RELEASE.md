# Can the clock use just the mean of a moving source?

No. Three source preparations give the same initial matter
rate within resolution. When both loops can change, observer
0 sees different later signs on the pentagon. Keeping the
separate rates predicts those readings.

At Level 1, use the [settled comparison](README.md) with
the stronger interaction. The active source hexagon is
$(5,7,6,20,23,21)$. Only the other links and the matter are
checked during the delay. Read the pentagon alone after 4096
ticks of observer 0. No result is selected by the final state
of the source. These are envelopes for the second detector sign.

| Initial hexagon | Forecast from the components | Withheld detector |
| --- | ---: | ---: |
| Label 3 | 0.965 to 0.997 | 0.940 to 1 |
| Positive sum of labels 0 and 6 | 0.124 to 0.154 | 0.098 to 0.179 |
| Negative sum of labels 0 and 6 | 0.124 to 0.154 | 0.098 to 0.179 |

The two signs of the sum remain tied. A classical mixture
with the same weights also passes this test. The changed
reading distinguishes the spread of the source. It does
not certify coherence. The [checks](test_release.py) use
all four spheres, both interaction strengths and the global
control. At the weaker interaction the single-rate prediction
for the sums misses by more than 0.16 on at least one sign.

## What the apparatus supplies

Keep a single set of changed gears for all three calibration
words 0, 3 and 6. With each word held, read the local matter
phases. One witness $x$ resolves a decrease in the ordinary
slot 6 reversal $d$ between 0 and 6. Use

$$
 p=\frac{d(0)-d(3)}{d(0)-d(6)}
$$

to set the probability at 6. The [calculation](release.py)
rounds the midpoint to a grid of $2^{-40}$, giving about
0.446215. This is a calibrated input. The controller can
launch $|3\rangle$ or
$\sqrt{1-p}|0\rangle\pm\sqrt p|6\rangle$.
Every initial matter slope is affine in the source field
share. The magnetic shift has no matrix element between
0 and 6. Thus the exact target weight $f(3)/f(6)$ gives
equal slopes. The reader checks compatibility of each
weighted interval with label 3 at the booked value. This
comparison concerns the first moments. Long phase trains
of the released sums need not agree.

## Two free circulations

Write $P=D_\Gamma$ and $Q=D_\Sigma$ for the bare pentagon
and hexagon operators. Each free face has a constant share
over its own sites. The matched self terms vanish separately.
One joining edge supplies two orders of the cross term.
Other face shifts cannot cancel all exterior changes except
in an inverse pair. Up to a common scalar the projected
generator on $13^2$ words is

$$
 H=a(P\otimes I+I\otimes Q)-\frac{\lambda}{90}P\otimes Q.
$$

The [independent calculation](test_release.py) constructs
all ordered products from the eleven separate price and
shift operators. A second check diagonalizes $Q$ alone
and sums the pentagon signal over all its frequencies.

The reader can avoid this diagonalization. Let $O=t_0 aP$
be the earlier measured matrix and $R_j$ the rate forecasts
from the three held matter calibrations. In later tick units
the part acting on the pentagon is

$$
 O\otimes(R_0 I-sQ),\qquad s=(R_0-R_6)/(6 f(6)).
$$

Here $R_0$ uses source label 0. The source-only term commutes
with this operator and drops out of either pentagon score.
The old field comparison gives $6f(6)$ by multiplying
$O_{66}/(-2O_{10})$ by $6/5$. No coupling, price or tick
duration goes to the forecast.

Replace $Q$ by its diagonal. The three label scores follow
by scaling $O$ by the respective rates. For either pure
sum take the weighted **scores** at 0 and 6. To bound the
error, differentiate the evolved score with respect to the
coefficient restoring the off-diagonal shift. At zero its
derivative has only one-step entries in the hexagon label
and has zero mean on all three launches. The shift has norm
one. Two commutators integrated over the ordered pair of
times give a Taylor remainder at most
$(2 k |s|\|O\|)^2/2$ at $k$ ticks. The forecast includes
this bound using interval upper limits. It is below 0.015
in the checked settings.

The [detector budget](DETECTION.md) applies with six signed
means over these three launches. The calibration uses four
sets of matter records and the earlier 38 loop settings.
For the direct numerical comparison the Gram and residual
tolerances are $10^{-12}$ and $10^{-10}$ at generator norm
below 260 and exposure at most 410. Replacing the computed
basis by its polar factor adds at most $520\cdot10^{-12}$
to the residual. The amplitude allowance $10^{-6}$ covers
this drift. All predictions concern finite checked releases.

## Why this signal alone cannot give a propagation speed

On mutually disjoint chordless faces, with no additional
exterior shifts surviving projection, the same expansion
gives only one-face terms and pair products of their
respective $D$ operators. They all commute. In a detector
on one face, every evolution factor missing that face
therefore cancels by conjugation. A local change beyond
its direct contacts cannot reach it through a chain of
such faces. This excludes passive relaying on that domain.
Allowing a shared link changes the operator because its
electric price depends on two circulations together.
