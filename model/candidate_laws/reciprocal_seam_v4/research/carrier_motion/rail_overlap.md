# When do two screens imply the same metric?

**2a to 2b.** Six matched events can align two local optical charts even
if P and Q use different directions, origins, time labels and units. On
a particular measurable class of overlaps, five comparisons of proper
clock rates force the expanding de Sitter branch of the
[current clocks](pair_history.md). Both claims are conditional.
The rail supplies a set of matched histories. The optical signals and
proper clocks in the reference test are simulated calibration examples.

[Replay](rail_overlap.py) · [Receipt](rail_overlap.json) ·
[Checks](test_rail_overlap.py) · [Clock identities](RailOverlap.lean)

## Which readings come from the rail?

The [P and Q material readers](rail_motion.md) process the marked
[histories](rail_tags.json) with launch G, tag 1 and no flip. P uses
the two signed flux records and a terminal electric bin. Q uses two
sightings and its own terminal electric bin. They match on all
4,194,304 copies and identify 72 distinct four-letter histories.
Counting a site at a specified stop once across copies gives 25 labels.
This pooling assumes reproducibility and the same clock preparation
across trials. Different records at stop 2 need not belong to one
realization.

These are follow-ups on Level 202, radius 3,000, seed 2026120202,
release 20261203-electric-seams-v1, manifest SHA-256
4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47.
The receipt binds four local inputs by digest. The independent local
positions use the registered polarization alphabet and rod convention.
The [G calibration](rail_clock.md) measures dates on unmonitored
copies. Under uniform modular spacing the ten date windows admit a
common step from 0.0914748 to 0.0917465 in G modular units. Transferring
this calibration to marked copies is a hypothesis. A modular step alone
gives neither an optical length nor a proper duration.

## How to compare the two charts

Each team labels its local cuts \(u_n=t-n\cdot\mathbf x\). Require rank
four for the rows \((1,-n)\). The directions need only be identified
within each team. Label corresponding events by a separate record.
Take the optical charts as conformally flat on the overlap and test
projective conformal changes there. Write
\(q(x)=|\mathbf x|^2-t^2\) and \(L(x)=(1,x,q(x))^t\). The bilinear
form \(J\) with square \(q(x)-rs\) on \((r,x,s)\) satisfies
\(2L(x)^tJL(y)=-q(x-y)\).

Choose six matched events \(x_i,y_i\) with independent lifts in both
charts. Require the squared intervals to agree in sign, including
zeros. For non-null pairs compare
\[
  q(y_i-y_j)/q(x_i-x_j)=w_iw_j,\qquad w_i>0.
\]
The log ratios are sums of the unknown log weights. A connected graph
with an odd cycle fixes them uniquely, since a discrepancy alternates
sign along each edge. The replay uses a triangle and three more edges.
The nine unused ratios must also agree. Then
\(T L(x_i)=L(y_i)/w_i\) preserves the form on two bases by equality of
their Gram matrices. Conversely any such form-preserving map with
positive first component gives those ratios.

For a further event divide \(T L(x)\) by its first component \(\alpha\)
to predict \(L(y)\), hence all Q cuts. Test the future orientation on
one timelike tangent and restrict to one connected positive patch.
An interval transforms by the factor \(1/(\alpha_i\alpha_j)\) in
squared units. A tangent transforms by \(1/\alpha^2\) in squared units.
No smooth extension outside this model is implied by a finite sample.
On triple overlaps two successive maps must equal the direct map
whenever they agree on six such matches in the same branch.

## Which clock comparison forces expansion?

From the optical map alone test the coefficient identity
\[
 (T L)_t-b_Q (T L)_0=t_P-b_P,
 \qquad t_P<b_P,\quad t_Q<b_Q .
\]
A nonzero spatial or final coefficient in the first row fixes \(b_Q\)
from the corresponding time-row entry. Check all the coefficients and
read \(b_P\) from the constant. The condition is restrictive. A generic
relative boost can pass the conformal comparison without selecting
this common future boundary in these time axes.

In each chart assume \(g=q(dx)/W(t)^2\) with a spatially homogeneous
positive polynomial \(W=dt/d\tau\) of degree at most two on optical-rest
clocks. This includes the bounded and half-line current clocks. A clock
moving in a chart requires the optical speed correction. At each panel
three proper intervals between four independently located optical
writes suffice to identify \(W\) if there is a fit. Two fits give equal
integrals of \(1/W\) on every interval. Each difference must vanish in
the interior of each interval, forcing equality of the two polynomials.
Absolute proper units remain free. There is no instantaneous detector
assumption in this comparison.

Compare \(\lambda=\alpha W_Q/W_P\) at one match, then reserve four
matches to test constancy. Choose three of the five simultaneous in P,
with distinct denominators, and two further P epochs. This tests equality
of the metrics after the conversion \(\widetilde W_P=\lambda W_P\).
Write \(z=t_P-b_P\) and \(W_Q(b_Q+u)=a+du+cu^2\). The three simultaneous
comparisons give three roots of
\[
 a\alpha^2+(dz-\widetilde W_P)\alpha+cz^2=0.
\]
Since \(z\ne0\), both \(a,c\) vanish. At three epochs we therefore get
\(\widetilde W_P=dz\). Polynomial identity extends this throughout the
overlap. Positivity gives \(d<0\), so both metrics have the expanding
flat de Sitter form \(q(dx)/[d^2(b-t)^2]\) in the same proper unit.
The Lean lemmas `remote` and `localClock` check these two polynomial steps.
This proof needs an independent clock class, the optical row check and
a common proper conversion. On an affine overlap with constant
denominator this particular three-position test has no power.

## Reference test and controls

Use the midpoint of the modular interval and supply a future depth
\(D=28\) in rod units at launch. Write \(r_k=-D\exp(-2\pi k\Delta s)\).
Take each team's independent positions from the material reader.
P uses \((r_k,\mathbf x_P)/8\) and adds 1 to time. For Q put
\(z=(r_k,\mathbf x_Q)/5\), \(B=(0,.115,.08,.03)\) and use
\[
    (z+Bq(z))/(1+2B\cdot z+q(B)q(z))
\]
with a further time shift of \(-1/2\). The denominator is positive on
the sample. Local directions factor the Gram of twelve trit contrasts,
with independent ordering. The code supplies two separate optical-rest
clock references with \(W_P=1.6(1-t_P)\) and \(W_Q=-.5-t_Q\). The
reconstruction gets the endpoints from the map and checks the two
reserved proper intervals per panel against the first.

* Fit eight directions at G0, G1, A1, B1, J2, K3 per team. Predict
  four Q readings at each of these and all twelve at the other
  nineteen labels. The maximum discrepancy on 252 reserved cuts is
  below \(10^{-10}\). A reflection in the spacelike normal to the first
  five lifts keeps those five fixed but moves a sixth reading by 0.176.
  The alternative preserves positive denominators and future timelike
  order on all 72 tracks. A separate boost test includes null probes,
  time reversal and one corrupted anchor.
* The inferred endpoints are \(1,-.5\). G2, B2, H2 give denominators
  \(0.77662,0.70970,0.58476\). The ratio from G2 is \(0.625\).
  All remaining labels agree to \(10^{-10}\). Equal constant clock
  rates instead give a spread of 0.19185 on those three positions.
  Replacing \(W_P/1.6\) by
  \(-z-0.1(z-z_{G0})(z-z_{G2})\) preserves the ratios at G2, B2, H2
  and G0 and changes K3 by 0.18034. This bounded clock tests the
  sufficiency of four rate comparisons in isolation. The independent
  proper interval readings also discriminate it.
* For fixed optical labels and denominators, normalize the Q linear
  coefficient to \(-1\). The five equations have inverse infinity
  norm below 206 in the displayed units. Thus a residual at most
  \(\epsilon\) per equation permits at most \(206\epsilon\) coefficient
  error under that normalization. Cut and position errors would also
  change the matrix. The replay thresholds test floating point
  consistency and give no instrument precision guarantee.
* Dropping the polynomial premise leaves an ambiguity. Add a small
  multiple of the derivative of \(\prod_j(t-t_j)\) to \(1/W\). On the
  compact sampled span a sufficiently small perturbation preserves
  positivity. All three proper intervals stay fixed even though the
  local rates change. The tests integrate both choices independently.

The missing experimental comparison is a set of independent optical
cuts and calibrated proper durations on the same marked preparation.
The supplied reference demonstrates how those readings could identify
a shared expanding metric. It gives no source response or dynamical
gravity result.

Run from the repository root.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B -W error -m "$m.rail_overlap"
.venv/bin/python -B -W error -m pytest -q --import-mode=importlib -p no:cacheprovider "$k/test_rail_overlap.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/RailOverlap.lean")
~~~
