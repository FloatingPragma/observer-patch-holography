# Can the loop meters distinguish a square and a fourth power?

**At the first opening they can, in the ensemble.** Homes 0
and 319 compare the same Level 2 Unison Spindle records.
The initial comparisons around a corner give two inputs.
Separate meters report the real parts of the triplet and
doublet traces. They respond differently to those inputs.
Looking at just one contact loses one response.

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
plans spend at most 0.038 by the union bound.
The earlier [288 preparations](../registration/LOCAL_TURN.md#replay)
informed the designs. For those exploratory scores use their
archive path and add `--pilot` to each grading command.

Use the [standalone Collider](https://github.com/muellerberndt/large-defect-collider/tree/5e1371f8276a9b01989c3dbc855c178da660f31d)
at the stated revision in a clean checkout. Set LDC to that
path. Use the [replay environment](../registration/BLIND.md#reproduce).
The first command after setting the package name needs a fresh
output directory. Skip it to check existing recordings. The
two grading commands verify the manifests, read the deliveries
and compare the scores. The symmetry test uses the saved
matrices. The last three commands check the finite
algebra with Lean.

~~~sh
p=model.candidate_laws.unison_spindle.two_readings
python -B -m "$p.panel" temp/two-readings "$LDC"
python -B -m "$p.study" temp/two-readings
python -B -m "$p.phase" temp/two-readings
python -B -m "$p.symmetry"
python -B -m "$p.moments"
python -B -m pytest -q model/candidate_laws/unison_spindle/two_readings
cd Lean
lake env lean ../model/candidate_laws/unison_spindle/two_readings/SeparateRings.lean
lake env lean ../model/candidate_laws/unison_spindle/two_readings/SpectralOrder.lean
lake env lean ../model/candidate_laws/unison_spindle/two_readings/Reciprocity.lean
~~~
