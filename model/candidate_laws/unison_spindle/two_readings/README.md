# Can the loop meters distinguish a square and a fourth power?

**At the first opening they can, in the ensemble.** Homes 0
and 319 compare the same Level 2 Unison Spindle records.
The initial comparisons around a corner give two inputs.
Separate meters report the real parts of the triplet and
doublet traces. They respond differently to those inputs.
Looking at just one contact loses one response.

**A random allocation predicts a change on other contacts.**
The [next-report test](ALLOCATION.md) uses the later part of
these same histories. It compares a finite angular response
from real traces with two independent detector channels.
Both resolve the effect with the allocating contact left
out of the electric measurement.
The [transfer control](GUARDED.md) leaves out every edge
reachable through the next appointments and still detects
the electric change on a separate panel of 800 starts.

The [circuit calculation](CIRCUITS.md) separates the two
responses at **every corner together**. It covers finite
spheres with the stated port and adjacency conditions.
Correcting the contribution of the neighbouring rings
needs no physical radius or clock. The resulting spatial
correlations at the first opening fall at least exponentially
with separation in corner steps.

[Measurement and uncertainty](METHOD.md) ·
[First comparison](PLAN.md) · [Electric phase](PHASE_PLAN.md) ·
[Spatial correction](SPATIAL_PLAN.md) · [Spectrum](SPECTRUM_PLAN.md)
· [Uneven intervals](SYMMETRY_PLAN.md)

## 2a · What the receivers can separate

Each of the **384 paired Level 2 preparations** supplied
at least eight active reports. None were omitted. The seeds
run from 1890093 to 2273093 by 1000. The 768 settlements
used 13 to 1,005 active reports each. The two receivers got
identical active records within each run. Spindle and Loom
have different hands but the same repairs and field reports
on each preparation. Count one field per pair.

At each of the 162 corners, take the signed sum of the first
contact differences and scale it to unit variance. Compare
its second and fourth standardized Hermite polynomials with
the two real traces. Centre each input across starts at the
same corner. The [first-product forecast](study.json) passes
the calibration check locally and at two corner steps
(upper tails 0.635 and 0.448).

| Real loop reports | Smaller singular value | Upper tail for one response |
| --- | ---: | ---: |
| First | 11.88 | 2.27 × 10⁻³¹ |
| One report later | 12.64 | 1.94 × 10⁻³⁵ |
| Five reports later | 7.28 | 3.15 × 10⁻¹² |
| Sum at lags 3–7 divided by √5 | 6.04 | 1.20 × 10⁻⁸ |
| Same sum with inputs two corner steps away | 0.26 | 0.967 |

The singular values use unit detector noise after projection.
The tests concern means at the actual settings, conditional
on the assumed detector law. All decisions use a cutoff of
0.001 per comparison with the split described below.

**What did the load history miss?** At fixed signs the
original local score beat all 1,999 fresh draws of comparison
magnitudes (tail 0.0005). At two steps 102 redraws did at
least as well (0.0515). Thus the local records retain
information about magnitudes. Neither comparison at two steps
establishes transport of both responses. Corner steps describe
which reports enter the calculation. They give no flight time.

### Which part can a change of meter explain?

The [phase test](phase.json) uses the entire accumulated
electric rotation of the doublet since the opening. The score
is −0.275 with the latest closing included and −16.289 if it
is omitted. The respective two-sided bounds are 1 and
4.86 × 10⁻⁵⁸. This distinguishes the order of the readings.
There is no conversion to seconds.

Using both electric meters to remove the subsequent rotation
leaves two local responses in the sum at lags 3–7
(upper tail 6.65 × 10⁻¹³). Using only signed transfers to
estimate the rotation leaves the second response unresolved
(0.763). These are different changes to the detector.

After correcting for shared contacts, the inverse matrix has
maximum absolute row sum 16.084 rounded up. At opening, the
two diagonal values are 0.997 and 1.029. Both exceed zero
(one-sided tails below 10⁻⁴²). The mixed entries are −0.024
and 0.034 (joint upper tail 0.730). Over the next seven
reports the mixed entries become detectable both before
and after electric rotation (joint upper tails below 10⁻⁵²).

### What if each interval has a different length?

Consider two possible explanations for the full sequence.

1. Two separate responses mix because the two instruments use
   different fixed coordinates. Their amplitudes may change
   freely at every report. This requires a common matrix space
   of dimension at most two.
2. The two readings may already be correlated. Their mean
   matrices can be made symmetric by fixed changes of the
   two instruments, with a positive semidefinite opening.
   This would hold for stationary real correlations invariant
   under time reversal with the same parity for both channels.

| Instrument | Common space, upper tail | Symmetry, direction tail |
| --- | ---: | ---: |
| Real traces | 6.16 × 10⁻³⁰ | 2.73 × 10⁻⁸ |
| Electric rotation | 2.02 × 10⁻⁴¹ | 0.000410 |
| Transfer rotation | 1.53 × 10⁻¹⁶ | 0.00250 |
| Spatial correction | 1.55 × 10⁻²⁶ | 6.80 × 10⁻⁸ |
| Spatial and electric corrections | 1.66 × 10⁻³⁹ | 0.000410 |

The [symmetry test](symmetry.json) requires both the sign
and direction tails to be at most 0.0005. All five sign
tails are below 10⁻²⁶. Thus the first explanation fails
for all five instruments. The second fails for four.
**Transfer rotation leaves symmetry unresolved.**

Neither explanation requires equal intervals. Both already
allow a common positive gain that varies with lag, since
multiplication by a scalar preserves the matrix space and
symmetry. The [Universes quarter comparison](https://github.com/muellerberndt/universes/blob/4331218a9b962bc67769ffa2a05c26e7aa1389b8/ANGULAR.md)
finds weaker late angular responses on Levels 4 and 5. It
measures different preparations and projections. A change
that depends on channel, place or preparation could affect
the present averages differently. In particular a driven
response to an opening comparison need not be a quiet
correlation.

### What if the reports are equally spaced?

The [spectral checks](SPECTRUM_PLAN.md) apply only if the
measured cross responses themselves are taken as the quiet
correlations. The following entries are one-sided lower
tails. Both instruments include the spatial correction.

| Required inequality | Original | With electric rotation |
| --- | ---: | ---: |
| Positive spectrum, square | 2.53 × 10⁻¹⁷ | 9.49 × 10⁻¹⁰ |
| Positive spectrum, fourth power | 0.0139 | 0.446 |
| Positive spectrum, sum | 5.61 × 10⁻¹⁰ | 0.00123 |
| Normal momentum order, first probe | 0.846 | > 0.999 |
| Normal momentum order, seventh power | 0.000649 | > 0.999 |

The square fails in both frames. For the original reports
the sum fails even under reciprocal changes of spatial basis.
The measured sum contrast is −0.532 with detector error
0.087 and delete-one-start error 0.090. With the rotation it
is −0.264 with errors 0.087 and 0.103. This second sum misses
the cutoff. The order tests require the extra normalization
and frequency assumptions in the [derivation](METHOD.md).
Only the seventh-power test on the original reports fails.
These results leave a different reference preparation,
temporal filter and independent physical clock open.

## 2b · What would establish depth?

The [earlier Gaussian example](../../unison_loom/DEPTH.md)
shows why the covariance ratio of the two Wick powers alone
is insufficient. Here the two detector answers are measured
separately. The first calibration uses their responses in the
executable law. The [paper](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1147-L1314)
requires compatible correlations at separated places and
times, positive spectral weights with the correct relative
tilt, and control of the long-history limit.

A proposed field in a ball must also predict measurements
that test its continuation. The [Universes wave comparison](https://github.com/muellerberndt/universes/blob/4d93100b3e03cdfabdd5eb693fc7e28365209424/WAVE.md)
excludes a particular vacuum filling at every constant step on
twelve larger histories. That comparison uses different
readings. A physical distance, a proper clock and a response
of the geometry to a calibrated source remain open.
The final law has not been found.

## Replay

The first design at `b80d5dbd6` precedes generation. The
electric, spatial and spectral checks at `a13d4260c`,
`174a352d8` and `eeedd972b` follow the start of generation
and precede grading. The test with uneven intervals at
`087e6ad87` follows generation and precedes grading as well.
Each family has its own error allowance. Together the five
plans spend at most 0.038 by the union bound under the stated
instrument laws. The two arms use the same seeds. Statistical
errors assume independent preparations across seeds. Replaying
a seed checks reproducibility and adds no independent start.
The [allocation follow-up](ALLOCATION_PLAN.md) on the same
starts has a separate allowance of 0.006.
The earlier [288 preparations](../registration/LOCAL_TURN.md#replay)
informed the designs. For those exploratory scores use their
archive path and add `--pilot` to the study and phase commands.

Use the [standalone Collider](https://github.com/muellerberndt/large-defect-collider/tree/5e1371f8276a9b01989c3dbc855c178da660f31d)
at the stated revision in a clean checkout. Set LDC to that
path. For the saved manifests the platform was Windows,
Node 22.14.0, Python 3.13.2, NumPy 2.3.5, SciPy 1.18.1
and python-flint 0.9.0. Use the [pinned packages](../../../../requirements.txt)
and one BLAS thread.
File digests can change across platforms. Each manifest
binds both receipts, the settlement length and the three files
for every preparation. Their SHA-256 digests are

* Spindle `cfa94a199ffa55ec5fa6350631e406efc3e8c71321e129ff4a78c123ec8d718d`
* Loom `6a58f0713d3f6bce64a4f801960eec6616d7674836c3954e6d54e7ec8f5f9abf`

The first command after setting the package name needs a fresh
output directory. Skip it to check existing recordings. The
study, phase and allocation commands verify the manifests, read the deliveries
and compare the scores. The symmetry test uses the saved
matrices. The last four commands check the finite algebra
with Lean.

~~~sh
p=model.candidate_laws.unison_spindle.two_readings
python -B -m "$p.panel" temp/two-readings "$LDC"
python -B -m "$p.study" temp/two-readings
python -B -m "$p.phase" temp/two-readings
python -B -m "$p.symmetry"
python -B -m "$p.allocation" temp/two-readings
python -B -m "$p.moments"
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_spindle/two_readings
cd Lean
lake env lean ../model/candidate_laws/unison_spindle/two_readings/SeparateRings.lean
lake env lean ../model/candidate_laws/unison_spindle/two_readings/SpectralOrder.lean
lake env lean ../model/candidate_laws/unison_spindle/two_readings/Reciprocity.lean
lake env lean ../model/candidate_laws/unison_spindle/two_readings/Allocation.lean
~~~
