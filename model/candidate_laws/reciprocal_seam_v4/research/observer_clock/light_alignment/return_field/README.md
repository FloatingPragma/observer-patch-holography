# How much of the electric field does the scale keep?

**A transverse field write has no common additive price
in the two measurements.** When the apparatus cancels the
entire static price, enabling those writes raises the
minimum by .00085 to .00497. When it keeps the mobile
charge's contribution, the increase is .01323 to .04547.
The two ranges exclude a single offset for this pair of
experiments. Neither price identifies an electron rest mass.

[Settings frozen before the volume test](PLAN.md) ·
[Controller](reference.py) · [Calculation](comparison.py) ·
[Bounds](BOUNDS.md) · [Tests](test_return.py) ·
[Scalar identities](ReturnField.lean)

## Which observer comparisons?

Use the [joined preparation](../joined/README.md) on Level 4
of `20261203-electric-seams-v1`, seed 2026120113,
manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
The archive supplies the reciprocal chart. The prices and
probabilities are calculations on a separate extension.
Each of 5111 active observers compares continuing records
counted from a matched release on its own clock. Matching
and the angular work unit per count are supplied.

Start from blank. Keep the partner of charge +3 in thirds at
observer 12 or 18 on separate copies. Open all 6787 mobile
links to the other charge of −3. Keep the pulse rotations,
1677 cycle signs, field frequencies and calibrated gain.
Measure the total work with the same [positive switch](../interchange/WORK.md).
Each observer reports whether the charge arrived and the
first failed command, if any. No address is measured during
the purchase.

The comparison changes the controller. In either setting
one can also cancel the transverse displacement on each hop
by applying its inverse. This charged control keeps the
gradient, address change, memory, rotation and reverse
transport. It requires collective field access. It isolates
the cost of allowing transverse writes in that setting.

## Which outcomes distinguish the settings?

Give each active observer one vote in the electric reference.
Compare one vote per active port. For the withheld test use
the [volume reconstructed from pulses](../bearings/VOLUME.md).
Each reporting observer gets the volume fraction of its
tetrahedron in the reduced mesh. All 5111 can receive the
charge, including those outside the 3342 reporting triangles.
Keep the same incoming vacuum trial chosen with equal
observer weights for all three references and both parks.
The control with transverse writes cancelled receives the
same trial. Subtract the fixed controller base of 2.

| Electric reference | Minimum with writes | Success at .218 | Success at .185 with writes cancelled |
| --- | ---: | ---: | ---: |
| Active observers | .18694 to .21541 | > .0836 | > .750 |
| Active ports | .18694 to .21521 | > .0899 | > .763 |
| Pulse volume | .18694 to .21435 | > .1175 | > .819 |

**Every .185 trial with writes enabled refuses.** The
.218 success bounds hold even with a .025 surcharge at
288, 290, 291, 480, 481, 482 and 483. Every accepted
input at .218 has position probability below .02065 on
that set, with or without the surcharge. This passes
all three [withheld criteria](PLAN.md). The volume
comparison tests a reference rule on the same chart.
It cannot decide which rule a physical observer uses
or establish three spatial dimensions.

For one preselected reference and park, try four
independent .185 purchases with the writes cancelled.
Four refusals have probability below .004. Restore the
writes. A single .185 acceptance contradicts the floor.
At .218 even with the surcharge, 64 independent refusals
have probability below .004. These are prospective tests
with ideal settings, separate from the much larger
[sample for the energy mean](BOUNDS.md#compare-the-energy-on-separate-copies).

For comparison, cancelling the entire static price in
the [joined experiment](../joined/README.md) gives
probability above .1136 on those sites for every .034
acceptance. The surcharge then moves the minimum by
more than .0047. With transverse writes cancelled that
shift is below .00016. The numerical estimate near
.000005 in the plan is smaller than the calibration
allowance. The two position tests use different credits
and controller settings.

## What travels with the charge?

After acceptance add a separate reserve, mark the address
and the minimum field flag, then release for one matched
interval. The probability per initial trial of a paid
charge arriving at a direct neighbour with both minimum
flags exceeds .0000318. With transfers disabled it is zero.
Take each successful charge to one of the two junctions.

| Junction | Signed interchange | Parallel axes | Rotation and interchange echo |
| --- | ---: | ---: | ---: |
| 1207 | .75 | .25 | .491627 |
| 1197 | .75 | .25 | .365065 |

A separate label commuting with interchange gives zero
echo. The [terminal test](../joined/RELEASE.md) gives
the displayed ideal probabilities within .015 for all ten
label comparisons together at 99% coverage, using 32768
independent successful inputs per setting and the stated
apparatus allowances. The counts in the replay sample
the ideal terminal probabilities. No archive of such
flights or detector counts enters the result. The supplied
rotation and port rules leave a perfect relay tied.

## What remains unresolved?

The held partner cancels from the static reference. Its
possible intrinsic price still has to be accounted for.
The [leaf comparison](../blank/README.md) bounds it by
1.38 × 10⁻¹⁰ under additive nonnegative holding prices.
Opposite shifts of signed inventory prices are invisible
on neutral purchases. No direction or reference is
selected by matching the electron mass. Identifying a
free particle would require independent readings of its
inertia and spatial rotations in the same measured
geometry and a calibration beyond this one chart.

## Replay

From the repository root with the model test requirements

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.research.observer_clock.light_alignment.return_field
python -B -m "$m.comparison"
python -B -W error -m pytest -q -p no:cacheprovider --pyargs "$m"
```
