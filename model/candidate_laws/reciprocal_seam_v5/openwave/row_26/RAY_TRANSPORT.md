# Does the probe turn like a light ray?

**2a · What changes.** Sending opposite probes separates their signal
from the response common to both. Changing the source changes this
difference at both HY and UT. At stop four even an unknown, fixed linear
calibration at each end fails the light-direction test below. With
additional stops the same detector can [recover the launch](JOINT_RAY.md).

**2b · Scope.** The test concerns a family of aims encoded by three
signs, with a fixed radial axis in each instrument frame on a given arm.
It excludes this assignment of a light direction. A polarization
measurement, a source-dependent detector, an aim-dependent change of
radial frame or several incident paths give different problems.
[How to test a bent ray](OPTICAL_RAY.md) specifies an alternative
using independently identified bearings.

[Plan](RAY_PLAN.md) · [Calculation](ray_transport.py) ·
[Counts](ray_transport.json) · [Exact check](test_ray_transport.py)

## Launch and readout

Use [Holographic World](../world/README.md) on v5 Level 202 job
`20261216-v5-r13952-02`, shot 0, fork 204. Manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The [111-home extract](../../research/holography/common/settled/returns/sites.json)
fixes the registration. Add 1600534000 to D,B,A,C,X,Z,U,T,H,Y in order
782,777,730,731,728,776,729,550,556,559. All later comparisons are
computed follow-ups on fresh preparations.

* Keep the [ten-home stock and supplies](../../research/holography/common/settled/stationprobe/README.md).
  Use the two balanced 54-visit programs equally, both exposures, and
  either load or transfer by ±1/16 as in the [material test](../row_27/material_rate.md).
  No receiver learns the source letter.
* Prepare the probe on H,Y using the [polar preparations](../../research/holography/common/settled/sky/sky.py)
  on H,Y,557,549 in that order. Z chooses the initial seat, Y adds
  one turn. X uses the two helper questions with success ½. Retain
  the command through preparation retries. Launch ±X, ±Y and ±Z
  separately. On separate copies test a hidden uniform choice of
  the three positive commands, then of the three negative commands.
* Release every link in repeated layers UT/BA, CU/TH/BD, CX/HY,
  XZ/AC. Use one U record per CU encounter following UT, and one H
  record per HY encounter. U and T stop after layer two, H and Y
  after layer three, on different copies. The remaining layers of
  that list commute with the respective local questions.
* On fresh copies read X, Y or Z using the four-seat analyzer above.
  For UT first carry the two alternatives to HY by whole exchanges
  TH, UT, HY, TH after the stop. These permute even the two occupied
  positions exactly. Keep both occupied and neither occupied as
  distinct outcomes, each with signed score zero. Only preparation
  failures are retried. An intervening placement mark removes both
  transverse differences. Closing TH leaves the local HY turn and
  prevents any UT response to the probe.

## A necessary test independent of the radial calibration

Form $M$ with columns half the output mean differences for opposite
input signs. A hidden mixture with probe mean $x$ and its opposite
therefore gives $Mx$ by linearity. The mixtures span an open set.
Allow any fixed nonsingular real matrices $P,Q$ for input and output.
If normalized $Px$ is a launch direction, the proposed arrival direction
is the normalization of $A Px$, where $A=QMP^{-1}$.

In a static spherical geometry the same ray conserves
$(r/N)\sin\beta$, with lapse $N$ and angle $\beta$ from the outward
radial. Allow both optical scales $S_i=r_i/N_i>0$ and both unit radial
axes $n_i$ to vary with the source. Within each arm take them independent
of aim. Thus on an open family of launch directions $z$ we require
$$
 S_0^2(1-(n_0\cdot z)^2/|z|^2)
 =S_1^2(1-(n_1\cdot Az)^2/|Az|^2).
$$
For invertible $A$ this extends to all nonzero vectors by clearing the
denominators. Both angular factors attain one, so $S_0=S_1$.
Zero and maximum require $A$ to map the radial line and transverse
plane onto their counterparts. Apply the identity to a unit radial
plus any transverse vector. The transverse lengths must all scale by
the radial gain. Thus $A$ is a scalar times an orthogonal matrix.

For the two arms let $M_+,M_-$ be the responses. The product
$M_+ M_-^{-1}$ must be similar to a scaled orthogonal matrix. In three
dimensions this has real eigenvalue
$c=\sqrt[3]{\det M_+/\det M_-}$, including reversed orientation.
If $\det(M_+-tM_-)=d_++u t+v t^2-d_- t^3$, then
$u^3 d_-+v^3 d_+=0$ is necessary. The [integer calculation](test_ray_transport.py)
propagates all 45 placements, omitting a common electric phase and
clearing powers of two. This equality fails on **every stop 2–9**,
for both interventions and both detectors. At stop one only T has
received probe information on UT and the matrix has rank one.
HY already fails on loading, while the two transfer responses there
are identical. An isolated rotation with unequal camera gains passes.

## Can the instrument resolve this difference?

At stop four use $n=2^{30}$ independent simulated trials per setting
drawn in aggregate from the calculated law. The 192 held probabilities
differ from the predictions using the six measured commands by at most
.000048. The [independent phase comparison](../row_27/visit_phase.md)
also confirms the +Y launch on HY. Moving the UT stop to the end of
its own turn changes the comparison.

For 72 entries of $M$ and the 192 held differences use simultaneous
error $e=\sqrt{\log(528\cdot10^6)/n}<.000137$. Each entry uses two
independent signed averages with half weights, and each held difference
uses a bin frequency and three averages with weights ⅓. Hoeffding
and a union bound give failure probability at most $10^{-6}$.

The determinant is affine in each entry separately, so its range on
the error box uses only the 512 corners. Neither range contains zero.
Across the resulting interval for $c$, the measured minimum singular
value of $M_+-c M_-$ must reach at most $3e(1+|c|)$ somewhere if the
calibration exists. Check 65 equally spaced points and subtract the
half spacing times $\|M_-\|_2$ for a continuous lower bound.

| Arm | Receiver | Lower bound | Allowed error at most | Decision at this precision |
|---|---|---:|---:|---|
| Load | HY | .00317 | .000855 | Excluded |
| Load | UT | .00219 | .000801 | Excluded |
| Transfer | HY | .00011 | .000825 | Unresolved |
| Transfer | UT | .00057 | .000826 | Unresolved |

The exact calculation resolves transfer for the specified law. The
finite comparison alone does not. An arbitrary change of calibration
between interventions could absorb any two invertible responses.

From the repository root run

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_26
.venv/bin/python -B -Werror -m "$p.ray_transport"
.venv/bin/python -B -Werror -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_ray_transport"
~~~
