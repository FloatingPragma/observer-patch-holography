# What a repeated echo would tell P and Q

**2b · Shared geometry.** On the eleven independently dated rail visits,
P and Q can each rule out two repeat echoes with all four appointments
in this list under direct identification with an expanding half-line
clock. If a tagged pulse sent at visit 0 returned at 1, a repeat sent
immediately would require another record between visits 3 and 4.
This is a conditional prediction. The [clock counts](rail_clock.md)
contain no such light comparison.

[Interval replay](rail_expansion.py) · [Receipt](rail_expansion.json) ·
[Independent checks](test_rail_expansion.py) · [Lean identities](RailExpansion.lean)

## Records and necessary calibrations

Use Reciprocal Seam v4, release `20261203-electric-seams-v1`,
seed 2026120202, Level 202 at radius 3,000. The run manifest SHA-256 is
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
These are simulated follow-ups with G at 1597177767. P reads
1597177765 to 1597177786 and Q reads 1597177412 to 1597177456.
Each team's own G return experiments identify its eleven appointments
on the chosen 1,8 modular corner. The simultaneous failure allowance
is below .000475. The comparisons here reuse those intervals. Repeated
turns of one fixed unwrapped phase on this corner also entail a common
step, used only where indicated.

The required further experiment is a labelled two-way signal along a
fixed comoving path. For each send and return the same observer writes
its own clock reading. The mirror reflects immediately, and independent
calibration removes any nonconstant optical lag. A fixed additional
optical length cancels between repeats. A body held at fixed radar range
can have equal proper round-trip durations in de Sitter space. It does
not implement the comoving comparison. Failure to receive a signal can
also reflect inadequate detection. A horizon claim from silence requires
a calibrated source, receiver, causal domain and continuation hypothesis.

The geometric implication assumes a common flat comoving optical chart
and the fixed-interval current clock of the spacetime paper,
Proposition `prop:pair-history-clock`. For direct identification, the same
G translation must act on the optical clock observables with the same
orientation, lift and modular normalization. That means matching the
action on those comparisons over the interval, including the launch
and recording triggers. The measured two-mode phase alone does not
establish this. On the same labels the [blinded reference](rail_reference.md)
changes the principal gap from positive to negative, with additional
sampling failure below .000394. Preserve the G reference.
The binary clock tests use unmonitored replicas. A timing protocol
that changes that evolution requires a new comparison. Reconstructed
directional delays and the third-write terminal field bins have no
assigned duration in this test.

## Two echoes bound the metric

Take \(s=0\) at the first emission and \(X=\exp(-\kappa s)\).
Direct identification sets \(\kappa=2\pi\). A fixed unknown positive
clock conversion permits other rates. Take \((1,y),(x,z)\) for the
two sends and returns in X and set \(R=(1-y)/(x-z)\).
Absolute optical units cancel, as does an additive clock origin.
For the future half-line \(t=a+A/X\) the same two optical lengths
give \(R=y/(xz)>1/x\).

For either other interval write
\[
 t=b-\frac{AX}{1+cX}, \qquad A>0,\quad c\ge0,\qquad
 d\tau=\kappa\ell\,ds .
\]
Here \(c=0\) is the expanding half-line. A pulse traversing optical
length \(Ad\) sent at \(u\) in X returns at
\[
 Y=\frac{u-d(1+cu)}{1+cd(1+cu)},\qquad
 D(u)=u-Y=\frac{d(1+cu)^2}{1+cd(1+cu)}.
\]
The second return requires \(d<x/(1+cx)\). The ratio
\(D(1)/D(x)\) equals one exactly for \(c=0\). For positive c
the ratio decreases as d increases, giving the sharp lower bound
\[
 R\ge\frac{(1+c)^2}{1+x((1+c)^2-1)}.
\]
When \(xR<1\), the metric coefficient relative to the de Sitter
metric with the same future tip and radius is therefore bounded
at every subsequent point on the same chart by
\[
 1\le(1+cX)^2\le 1+\frac{R-1}{1-xR}.
\]
Write \(q=cX\). The relative expansion rate is
\(\ell H=(1-q)/(1+q)\). The spatial and temporal flat-slicing curvature
coefficients relative to \(1/\ell^2\) are
\(1-4q/(1+q)^2\) and \(1-2q/(1+q)^2\).
A future measurement with sends 0 and 2 on the direct clock and
\(1\le R\le1.01\) after all errors would bound the metric excess by
.01476, the expansion rate discrepancy by .01460 and the two curvature
discrepancies by .02898 and .01449. Even a small finite bound
leaves a sufficiently long bounded optical past possible.

## Tests on the available dates

The first test deliberately permits the eleven date intervals to vary
independently. There are 55 ordered send--return pairs per team. Among
825 choices of two such pairs with strictly ordered sends and strictly
ordered returns, the larger divided by the smaller exponential drop
always exceeds 1.01709, with the closest test at 6 to 7 and 7 to 10.
Thus no exact repeat of one path on the direct de Sitter clock can be
registered solely at these visits. Additional detector writes could
supply the intervening appointments.

For a prospective echo at 0 to 1, immediate repetition gives
\(Y=2X_1-1\), requiring a recorded date in (.32359,.33985).
A repeat at 2 requires a drop larger than the remaining \(X_2\).
No return follows in the continued expanding half-line. In the bounded
interval a return would require \(c>.283\), hence \(\ell H(0)<.559\).
For a pulse at 0 to remain repeatable from 10 on the direct de Sitter
clock, its initial duration must be below .000510 modular units.

A separate control allows constant home clock delays before emission
and after return. Their exponential factors convert the half-line
formula into \(Y=mX-d'\) with both constants positive. Three echoes
then have equal adjacent secant slopes. A bounded interval gives a
strictly concave fractional linear map of X for a nonzero flight, since
\(Y'(u)=[1+cd(1+cu)]^{-2}\). Constant home delays preserve that
concavity. Neither model includes variable delays at a remote reflector.

For this control intersect each date interval divided by its positive
visit index on the fixed G clock. This gives
\(.091474<\Delta s<.091747\). A nonzero path with affine return in X
requires increasing round-trip durations on this progression.
For three candidate pairs \((i,j),(k,l),(m,n)\) in increasing order,
the ratio of the second slope to the first is
\[
 r^{l-k-j+i}\frac{(1-r^{n-l})(1-r^{k-i})}
 {(1-r^{l-j})(1-r^{m-k})},\qquad r=e^{-2\pi\Delta s}.
\]
Bounding each positive factor at the two allowed endpoints gives
absolute discrepancy from one above .00431 for all 462 triples.

## A positive schedule with unknown conversion

Calibrate out the delays. A constant positive rate with unknown
conversion leaves \(r=\exp(-\kappa\Delta s)\in(0,1)\).
Asking what the two prospective pairs 0 to 1 and 2 to 4 imply gives
\(1-r=r^2-r^4\), so \(r^3+r^2=1\).
The rate would be in (3.0649,3.0741), about 49 percent of the direct
value. This predicts two held pairings, 3 to 6 and 4 to 9.
They are testable alternatives chosen after enumerating the admissible
patterns. No appointments have been interpreted as observed echoes.

For a pair of pairs at increasing sends, the ratio of their drops
is the ratio of the integrals of \(e^{-\kappa s}\) over the two
windows. For ordered endpoints it increases strictly with \(\kappa\),
since its logarithmic derivative is the difference between the two
weighted mean dates. At zero rate the ratio tends to the duration
ratio and at infinite rate it diverges. Thus precisely the pairs with
strictly increasing durations admit a fit. For longer lists divide
each equal-drop polynomial by the common factor \(r^i(1-r)\) from
the first send through the first difference, then count roots of
the common polynomial in (0,1). There are 330 two-echo patterns, 15
triples, two quadruples and no quintuple. The other quadruple shifts
the displayed pattern by one visit. A second calculation bisects
every two-echo fit and compares all 55 drops directly.

Even without a current-clock ansatz, assume a flat comoving optical
chart with \(\tau=\alpha s+\beta,\ \alpha>0\), and a monotone
expansion rate. The function \(\log(e^{\kappa s}dt/ds)\) has derivative
\(\kappa-\alpha H\), so is convex or concave. Equal path lengths and
equal exponential drops on the three disjoint interiors at visits
0 to 1, 2 to 4 and 4 to 9 give identical averages of
\(e^{\kappa s}dt/ds\) weighted by \(e^{-\kappa s}\).
Its logarithm takes the same value at three interior points. Convexity
or concavity then forces constancy between the outer two, in particular
from 1 to 4. This establishes \(H=\kappa/\alpha>0\) there under the
stated hypotheses. For strictly increasing H the third window is too
short, giving a later return than 9 or none.

## Replay from the repository root

```sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
.venv/bin/python -B -m "$m.rail_expansion" | cmp - "$k/rail_expansion.json"
.venv/bin/python -B -m pytest -q "$k/test_rail_expansion.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/RailExpansion.lean")
```
