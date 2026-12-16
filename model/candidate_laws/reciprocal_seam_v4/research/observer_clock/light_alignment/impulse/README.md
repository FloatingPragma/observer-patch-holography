# Can charge motion and pulses calibrate the same rest energy?

**A phase command moves the charge in the reconstructed
coordinates. Its response is too small for the tested
energy conversion.** With the work register at .218 or
less the conversion requires an impulse curvature of
at least 16.014. Every affordable input gives less than
11.383. This excludes the conversion with these position
readings even if the transfer rate is reduced.

An [electric position reader](ELECTRIC.md) uses the
gradient field of whole pairs instead of averaging
corner positions. The radial part of the response is
below 6.4% of its trace. A local three-dimensional
conversion using the pulse tensor requires over 32%.
The [five-site detector](camera.py) can recover both
responses from position probabilities after a supplied
coherent transfer.

[Questions and withheld tests](PLAN.md) · [Position rule](ruler.py) ·
[Receiver](receiver.py) · [Bounds](BOUNDS.md) ·
[Replay](experiment.py) · [Independent checks](test_impulse.py) ·
[Scalar identities](Impulse.lean)

## Which observer makes the measurement?

Use Level 4 of `20261203-electric-seams-v1`, seed
2026120113, manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
The archive supplies the reciprocal chart. Keep the
[separate charge extension](../return_field/README.md),
its 5111 active observers and the parked partner at
12 or 18 on independent copies. A charge of −3 in
thirds and its opposite are purchased from blank.
Keep every refusal. Compare the three electric references
with no seven-site surcharge. Work is in radians per
matched count above the controller base of 2.

Each observer counts continuing appointments from the
release on its own clock, waits included. Matching the
clocks is supplied. The [pulse survey](../bearings/VOLUME.md)
recovers three coordinates from signed first drops.
Multiply them by 1000 and round to five decimal places.
The position X reported upon detecting the charge is
the average of the distinct pulse corners at that
address. The 261 observers with no active response
use their silent group's sole boundary value. Position
is a score of a detector record. It need not locate a
particle between readings. The scale factor cancels
from the comparison. The averaging rule is an explicit
hypothesis about the relation between the two readers.

## Three independent readings

1. **Pulse.** Use the three coordinate differences on
   each recovered pulse link. Sum their squared lengths.
   Divide by nine times the total recovered area. This
   gives C = 3.4911724, a measured stiffness scale per
   squared count. The factor nine comes from the signed
   first-drop action. Interpreting C as the sum of three
   squared propagation speeds is a hypothesis.
2. **Charge.** At release record positions on one group
   of copies and the odd transported signs in five
   matchings on other copies. These give K, the summed
   change in current per small applied phase gradient.
   The same K is the summed second derivative of mean
   work under the phase gradients. No purchase price
   enters its readout.
3. **Motion.** On fresh purchases resolve the remaining
   credit into bins of width at most 10⁻⁷ without reading
   the location. Bring the available energy above the
   base to 8192. For each axis choose a cut uniformly
   between −38 and 38. Apply a positive or negative
   quarter turn to the charge above that cut. Let the
   entire charged system move for one matched count.
   Stop and record X, scoring zero on a failed switch.
   Multiply the difference of the two signed means by
   38 and add the three answers. Call this T. It reads
   the displacement response after a finite wait.
   The derivation allows T and K to differ.

## What fails?

Suppose a single free branch at rest has squared energy
E² + qᵀDq to second order in the calibrated impulse q.
Take the energy E from the work register, the trace of
D from C and the branch curvature from K. Differentiating
requires **E K = C**. These identifications are jointly
testable. A kick that also excites internal motion need
not read a single branch curvature.

| Transfer rate | Credit | Success probability above | K | T after one count | C divided by K at least |
| --- | ---: | ---: | ---: | ---: | ---: |
| π/4 | .218 | .0836 | 1.499 to 11.383 | .366 to 11.798 | .3066 |
| π/8 | .185 | .118 | 1.028 to 7.206 | .572 to 7.321 | .4844 |

All six reference and park combinations are covered.
The T intervals include finite work and bin resolution.
The bounds hold on the entire accepted band including
arbitrary field occupations and transported label inputs.
A uniform reduction from π/4 at any credit up to .218
leaves E K / C below .711 for nonnegative E at most
that credit. A change of angular units or a common
rescaling of X cannot remove the discrepancy.

The result leaves open a different mapping to the
charge detectors, a different light calibration, an
internal contribution to recoil, and a different
transport law. In particular the requested trace
identification does not follow from the three-dimensional
rank of the pulse readings. There is no electron mass
estimate or physical speed calibration here.

## Which checks were independent?

The [withheld half-rate comparison](PLAN.md) has positive
motion and misses the same conversion. In the charged
control cancel the transverse writes, keeping the
gradient, rotations and memories. Compare at the
numerically lowest vacuum line for equal observer
weights. Its energy is .17291874 at both parks within
the displayed precision. The square check places the
minimum within .00001 below the proposed value for the
numerical matrix. This control uses a separate stationary
input. It does not infer a rate by conditioning on the
lowest purchase of the full system.

| Park | Simulated position and sign estimate of K | Work curvature | T from all cuts |
| --- | ---: | ---: | ---: |
| 12 | 7.61464 | 7.60955 | 7.38043 |
| 18 | 7.61906 | 7.60955 | 7.38043 |

Each estimate uses 446920 independent synthetic attempts
per setting, seeded with the park address. The joint
99% sampling allowance is .15 per estimate. The replay
also evolves both signed commands at the cuts through
1430. Erasing the command while leaving the timing and
cut settings unchanged gives zero on every axis. This
follows the [label control](../../../../openwave/row_26/one_site.md)
on Bernhard's pulse probes. A small ring with independent
wave and charge rates can pass or fail the curvature
comparison. No Collider flight sample enters these
calculations. The calculated probabilities assume the
declared controls and phase calibration.

## Replay

From the repository root with the model test requirements

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.research.observer_clock.light_alignment.impulse
python -B -m "$m.experiment"
python -B -W error -m pytest -q -p no:cacheprovider --pyargs "$m"
```
