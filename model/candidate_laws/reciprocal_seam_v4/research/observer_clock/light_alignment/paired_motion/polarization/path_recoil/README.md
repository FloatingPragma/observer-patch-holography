# Can the moving charge predict its resting price?

**Two observers recover .0277752 to .0277801 radians per
matched count from charge transfers with a path counter.**
Each interval overlaps that observer's separate single-charge
reading against a store. A reserved three-axis setting tests
the direction of transfer as well as its price. On the same
setting two freely released additions separate more often
than two additions with persistent source labels.

The price belongs to the [fixed fork](../fixed_fork/README.md)
on a [299-report instrument](../rotated_chart/README.md).
The counter uses the leg orientation between reflections.
Counting ordinary endpoint displacement gives zero change of
the lowest price for every setting. This distinction limits
the physical interpretation of the inferred inertia.

[Plan](PLAN.md) · [Path and gap](RULER.md) · [Charge and work](READINGS.md) ·
[Two sources](EXCHANGE.md) · [Checks](test_paths.py) · [Scalar proofs](PathRecoil.lean)

## 2a · What the two observers read

Use Level 202 radius 3000 of `20261203-electric-seams-v1`,
seed 2026120202, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
Observer 0 at 1597151118 uses the optical positions. Home
1597151106 uses signed arrivals. The [shared registrations](../../README.md)
supply the paired reports. Both replays check the extract and
contact digests. Both homes reconstruct the same 776 edges at
centre 5854 and keep all reflected attempts. The added instrument
and its counts are simulated on these registrations. The two
homes share the input geometry and use different sampling streams.

Match release and stop by each home's own continuing records.
Each builds its own counter from the surveyed bearings, applies
the same input settings and observes an added lower with outward
reading −3 in thirds. The clock rates, the corresponding length
between reports 0 and 1631 on the parent survey and the rule
for reflecting omitted attempts are supplied.

| Rest bias or price per matched count | Observer 0 | Home 1597151106 |
| --- | ---: | ---: |
| X/8 transfer | .0277726 to .0277822 | .0277733 to .0277828 |
| Y/16 transfer | .0277752 to .0277801 | .0277752 to .0277801 |
| Stationary addition | .0277739 to .0277808 | .0277742 to .0277810 |
| Stationary withdrawal | .0277743 to .0277812 | .0277743 to .0277812 |

The moving estimate uses doubled stops and two quarter phases.
It receives no stationary price, neutral frequency, electric
arm reading or empirical mass. The stationary comparison uses
the [eight-count seat instrument](../fixed_fork/DETECTOR.md).
A one-link reduction of the trunk preserves the moving estimate
and reverses both stationary costs. The standing comparisons
distinguish that alternative.

## 2b · Does the calibration travel?

The [three-axis repetition](https://github.com/FloatingPragma/observer-patch-holography/commit/db211ad1bd445b27129e12353777220b7b0cc627)
fixes (X−2Y+2Z)/80 and the prediction code before computing
its records. The mixed setting (2Y+Z)/64 also served in
development. Both settings use measured neutral transfers
and the intersection of the X and Y intervals at each home.
Neither uses a charged count at the test setting to forecast it.

| Three-axis reading | Forecast at observer 0 | Observer 0 | Home 1597151106 |
| --- | ---: | ---: | ---: |
| Both B seats full at 23 | .002723 ± .000060 | .002723 | .002723 |
| Parked charge comparison at 23 | .799131 ± .000032 | .799131 | .799133 |
| Both B seats full at 46 | .006994 ± .000115 | .006994 | .006994 |
| Parked charge comparison at 46 | .979388 ± .000060 | .979389 | .979389 |
| Y in phase at 46 | −.010298 ± .000255 | −.010298 | −.010294 |
| Z in phase at 46 | .022413 ± .000255 | .022414 | .022413 |

The inferred moving price at the three-axis setting is
.02788392 ± .00000240 at observer 0. The fork gives .02788406.
Independent [charge and vacancy clocks](READINGS.md#can-independent-clocks-detect-an-opposite-price-shift)
bound an opposite price offset below .00000056 at both homes.
Reversing the directional term preserves the two prices and
all unsigned rail transfers. The Y result at 46 changes to
+.02241. Shortening the trunk moves the parked result to .22144.
The [two-source experiment](EXCHANGE.md) resolves exchange
while retaining the full turn and energy comparison on this
family of modes.

## Scope of the result

The design supplies coherent selection of the lowest two
modes, band encoding and a charged fork for each singular
value. The Y/8 setting loses the resting detector. The chart
has discrete turns. The signed path observable, calibrated
tag axes and comparison between copies do not establish an
ordinary macroscopic spatial rotation or a free momentum
in three-dimensional space. A programmed doublet with the
same operations remains tied. The bank gives no correspondence
to laboratory seconds or identification of a charged lepton.

The [registered v4 control](../fixed_fork/test_fixed_fork.py)
has zero arrival across the same 18 links in eight writes.
The separate favourable ordering with 36 visits exceeds .95.
The fork's composite coupling and its mode transformations
are design inputs. No extension of the registered predictions
or change to the electron grade follows.

## Replay

From the repository root with the [test environment](../../../../../../../../requirements-tests.txt)

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 SYMPY_GROUND_TYPES=python
m=model.candidate_laws.reciprocal_seam_v4.research.observer_clock.light_alignment.paired_motion.polarization.path_recoil
python -B -W error -m "$m.experiment"
python -B -W error -m "$m.flight"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m"
```

[Charge replay](experiment.py) uses stream 15 and
[free motion](flight.py) uses stream 16. The address and seed
complete each random key. Each setting uses 2³⁸ simulated trials.
The printed JSON retains counts, predictions and control outcomes.
