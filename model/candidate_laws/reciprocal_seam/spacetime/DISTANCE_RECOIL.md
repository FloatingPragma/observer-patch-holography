# What the observer needs before weighing a free particle

The collider figures on this page use the commissioned source at the archived revision. Reproducing them requires the original LDC fixtures, pulse settings and detectors. The electric release requires new receiver records on its flux-carrying seams. [Current preparation and readout](../coupled/ELECTRIC_READERS.md)

The optical receiver can measure the number of gateways to a tagged station. Those first-arrival readings fail a necessary condition for simultaneous distances in a locally flat inertial frame. On the material side, observers can recover an unknown rest energy from independently measured recoil on a relativistic calibration preparation. The same inference fails on the tagged guide even when the rest energy and propagation speed are both allowed to float. Optical detector receipts (recorded LDC path `docs/LSS/data/echo-ruler-audit.json`) · [Momentum and energy receipts](../particles/standard_model/recoil-rest-inversion.json)

## A held geometry test for the distance reader

The native station wiring comes from a strict birth on each of the Level 13 and Level 202 fixtures, at centres 573,049 and 1,431,127,786. Three charted transponder mounts were selected from each of shells 1, 2 and 3. We chose separated mounts to discriminate between spatial and network distance. Each engine replay uses all the reciprocal links in its finite fixture. At each of the six pairwise baselines, separate pulses supply the outbound and inbound click distributions. We model the local reply with a declared turnaround delay. For each of the 36 settings we draw more than a million synthetic round trips from the combined distribution, retaining the missed detections alongside the click counts. The distance used in the test is half the delay-corrected first return. The survey selects the stencils independently of the sampled counts. Readout code (recorded LDC path `tools/echo-ruler-audit.mjs`) · [Earlier active echo to a tagged material stock](RADAR_STATIONARITY.md)

At both centres and all three tested depths, the echoes give the same pattern. The inferred ranges to the three lamps are $d,d,d$, and the three inter-lamp distances are $2d,2d,2d$. For lamp positions $x_1,x_2,x_3$ relative to the centre, the common flat-ruler condition is

$$
\sum_{i<j}|x_i-x_j|^2
=3\sum_i |x_i|^2-|x_1+x_2+x_3|^2
\leq 3\sum_i |x_i|^2 .
$$

The two sides from the echo readings would be $12d^2$ and $9d^2$. This excludes that proposed ruler on a flat simultaneous slice of any dimension. Even with a common overall conversion, at least one distance in each of the six selected stencils must differ by **7.179%** or more from the inferred distance, measured relative to that inference. To see the bound, replacing each $2d$ by as little as $2d(1-\epsilon)$ and each $d$ by as much as $d(1+\epsilon)$ still violates the inequality unless $\epsilon\geq(2-\sqrt3)/(2+\sqrt3)$. This is a test of first returns on these stencils. It does not exclude curved signal paths, a different field response, a shared proper ruler acquired through wavefront curvature, or a flatter effective geometry at larger scales.

## A recoil measurement with neither the rest gap nor the speed supplied

The motion test needs local receiver clock readings at the signal events. A clock carried by the tag, if available, tests the reconstructed proper time independently. The range calibration has to survive withheld geometry and remain compatible across observers. A common signal speed also needs a propagation reference. The available electric beat is measurable in two prepared charts but remains carrier-dependent. The original matched booking lacks a reception clock for that signal. Independent switched-source and two-frame timing (recorded LDC path `science/INVARIANT_SIGNAL_SPEED.md`) · Original booked flight records (recorded LDC path `docs/LSS/data/native-flight-timing.json`)

Once the observer reads a calibrated momentum $p$ and a kinetic energy gain $K$ of the same released excitation, the relativistic shell with a common speed parameter demands

$$
K(p)^2+2G K(p)=c^2p^2 .
$$

Here $G$ is the unknown rest energy. Two distinct impulses give two straight lines for $c^2$ as a function of $G$. The intersection fixes both parameters if the lines are distinguishable. Hold out the other impulses and compare their energy readings. This works in internal units. An SI metre and second need not be chosen to test the identity. The excitation's rest mass in any calibrated system is $G/c^2$. [Finite mass-shell identity](../../../../Lean/Geometry/MassShellKinematics.lean#L70)

On the registered 30-port guide linked to the Level 13 birth at 1,014,048, independent translation quadratures measured the positive momentum label and a phase clock measured the gain relative to the stationary preparation. Every setting used fresh signed acquisitions at powers of two to resolve winding. The first two momenta trained $G,c^2$ and four higher momenta were withheld. This adds an unknown rest gap to the earlier fixed-gap test.

| Preparation | Vacancy-referenced stationary gap | Gap inferred freely from first two recoils | Held momentum checks |
|---|---:|---:|---:|
| Single | 16 | 2.9129–2.9133 | 0/4 |
| Symmetric pair | 16.94118 | 0.0856–0.0858 | 1/4 |
| Weak singlet pair | 17.93750 | 0.0909–0.0912 | 1/4 |
| Relativistic calibration preparation | 1.40 | 1.3999–1.4002 | 4/4 |

These values are native energy units. The fitted speed coefficients from the three guide preparations also have disjoint intervals. Giving each branch its own free fit still fails to reproduce the guide spectrum. With lattice momentum $p=2\sin(k/2)$, the actual guide law gives $K/p^2$ constant and $K^2/p^2$ increasing. Therefore varying a finite static $G$ cannot resolve the mismatch within that momentum identification. For the exact uniform long-guide bands the stronger common-ruler check follows from $K_i=A_i u(k)$ with $u(k)=1-\cos k$. Equating $K_i^2+2G_iK_i$ across two branches at two distinct nonzero $u$ forces the squared coefficients $A_i^2$ to agree. The single and pair coefficients differ. No common nonlinear remapping $p(k)$ fixes that exact family on one clock and energy scale. [Independent long-guide solution](../particles/standard_model/INDEPENDENT_COMPOSITE_CHECK.md)

## Comparison that can close the physical premise

Use an active readout that responds to the *arriving material tag* at independently surveyed detectors. The crucial record is a shared event identifier linking the launch to a detector's own receipt of the same tag. Calibrate the detector geometry and clocks separately from the candidate's motion. Include a blank launch and a scrambled tag to check which events the instrument actually distinguishes. The open-seam stationary material pair supplies a target control for the readout.

In the smallest radial test, record a prompt, tagged echo at two epochs. If $t_-$ and $t_+$ are the emission and return readings on the observer's clock, the dimensionless radial velocity is

$$
\beta_r=\frac{v_r}{c}=
\frac{\Delta t_+-\Delta t_-}{\Delta t_++\Delta t_-} .
$$

This follows from radar time $(t_++t_-)/2$ and range in light-time units $(t_+-t_-)/2$. It is independent of SI conversion. It assumes the echo uses the independently calibrated propagation reference in a locally inertial chart. Use prompt replies or measure the reflection events at the target if turnaround is finite. With bearing readings $\hat n$ in the same chart, the spatial coordinate in light-time units is $(r/c)\hat n$. Two observers should reconstruct the same interval $\Delta T^2-|\Delta[(r/c)\hat n]|^2$ between the same two tagged events. Use calibration events to fit their relative frame and reserve later tag arrivals and one off-axis sightline as predictions. A stable range and bearing in one frame, with independently bounded total momentum, provides the rest control. A fit of the resulting energy and momentum should then predict a held recoil magnitude. The tested graph first-return ruler and the bare guide inertia do not discharge these physical premises.

Replay from the respective checkouts.

```sh
# large-defect-collider
node tools/echo-ruler-audit.mjs --verify

# reverse-engineering-reality
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -m model.candidate_laws.reciprocal_seam.particles.standard_model.recoil_rest_inversion --verify
```
