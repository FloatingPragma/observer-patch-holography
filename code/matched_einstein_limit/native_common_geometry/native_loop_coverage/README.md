# Native four-station loops and proper-area coverage

The native carrier supports a complete sequential four-station clock experiment. It gives nonzero closed-word completion probabilities and head-history information beyond independently reset flights. Those records do not identify the transverse proper-loop instrument in `../transverse_loops/`. This is a bounded test of that physical interface, with no new geometry law installed.

The faithful two-head preparation is the same reference as `native_overlap_stress.measure.source()`, on the eighty-cell Interval Echo board. The native contact strength remains eight. The mobile starts at station zero; the retained head source, native Hamiltonian and exchange-clock normalization are unchanged. The target words are

```
0 → 1 → 38 → 39 → 0
0 → 39 → 38 → 1 → 0
```

At each appointment observers inspect only the next target. A miss is the coherent complement of that target; a hit locates the mobile there without reading or resetting the heads. The next leg starts immediately. Every run ends with either the completed word and its clock time or a twelve-tick timeout and its completed stage. No unsuccessful run is postselected away. Each word has 495 successful timing histories and 299 timeout prefixes. Erasing intermediate timing labels gives the thirteen-outcome instrument deposited in `calibration.json`.

The native generator permits coherent paths throughout the carrier. A target word does not guide those paths around a proper circle, fix a physical transverse tangent, or measure the enclosed area. The four enrolled targets lie on the marked native path; no additional proper radial marker, boundary screen or transverse guide is enrolled by the word.

## Native results and controls

The table gives reference-source completion probabilities for the forward word. Both words, both charges, both parities, the ordinary unread-sign stock and independent-partner stock are retained in `results.json`. The original compensated, fixed-radar-volume source directions are also evaluated as tangent contrasts; the radar volume is not relabelled a proper volume.

| Inspection mesh | Deadline | Vacancy completion | Excess completion |
| ---: | ---: | ---: | ---: |
| 1/2 | 6 | 0.000261775471853 | 0.000322853749339 |
| 1/4 | 3 | 0.000007274967297 | 0.000021439091611 |
| 1/8 | 1.5 | 0.000001640253833 | 0.000002467665024 |
| 1/16 | 0.75 | 0.000000009256950 | 0.000000011561574 |

The completion-probability propagation and arithmetic allowance is below `9.55e-13` for every row. These are complete finite-model probability predictions, not sampled laboratory counts. The admitted source is its calibrated faithful center. Any additional preparation trace-distance uncertainty `eta` changes an event probability by at most `eta` and a capped elapsed-time expectation by at most `deadline * eta`; the source hash and center are retained so a physical preparation error can be carried explicitly.

The reset control replaces the head coins by the same conditional source within their retained parity after every successful relay. The mobile remains at the measured relay station. At mesh one-half the retained/reset total variations are `0.00551092123` and `0.00370396456` for the two vacancy words, and `0.03935671255` and `0.00428410101` for the excess words. Thus a closed word contains genuine material memory; it cannot be predicted merely by multiplying fresh-flight probabilities. Reset outcomes are paired with the integer first-arrival matrices using exact rational arithmetic, with their separate carried native error in the receipt. Resetting is an explicit apparatus change, not a changed gravity law.

The changed-carrier control removes all cross-port generator entries and preserves every on-port block. The resulting exact block diagonal generator cannot reach a distinct first target. Its complete probability law is therefore timeout at stage zero with probability one, for every mesh, source and parity. The replay checks the actual native matrix entries for this control.

## What the clock refinement does and does not establish

The four clock meshes hold the same stations and native Hamiltonian fixed. Their twelve-tick deadlines are respectively six, three, one-and-a-half and three-quarters in the exchange clock. For the forward vacancy word the capped elapsed times are approximately `5.99979906449`, `2.99999768338`, `1.49999973394`, and `0.749999999331`. The apparent shrinking clock range is principally the shorter timeout; completion coverage decreases by more than four orders of magnitude. This is a detector/deadline refinement. There is no independently identified shrinking proper-ball family in these records. The finite inequality `censored_clock_mean_bound` proves that every normalized clock distribution censored below a deadline has a mean below that deadline, regardless of a geometric interpretation.

There is also a direct conditional falsifier for reusing the existing proper-distance completion as a unit-speed edge polygon. The independently deposited reciprocal station calibration puts every edge above `13/5`, so the four-edge proper perimeter exceeds `52/5 = 10.4`. Every native completion in the original instrument occurs by six, with positive probability far above its numerical allowance. It therefore cannot be that polygon traversed at unit speed. `four_edge_loop_exceeds_six` checks the finite inequality. This excludes that particular conversion from the material clock word to a proper null loop. It does not exclude slower material probes, a separately calibrated characteristic speed, another geometric decoder or OPH gravity.

The station construction fits reciprocal projected distances; the raw directed material clock means have a nonzero scalar clock-fit residual. The comparison does not assume those raw means already constitute an exact stationary optical metric.

## A concrete coverage pair

The existing station construction admits the two smooth completions

```
h± = h_round + (x × dx)ᵀ B± (x × dx),
B± = diag(3, 1, 2), diag(1, 3, 2),
```

with the fixed smooth cutoff in `station_balls/timelike_areas`. They preserve all fifteen calibrated reciprocal station distances, the centered rest-ball areas and volumes, and every geodesic-edge polygon perimeter. Their boosted contraction at `u=(5/3,4/3,0,0)` differs by `32/3`. The actual native loop law above depends on the same native generator, source, target projections and exchange clock in both assignments; the smooth completion is not an input to that law. Attaching either completion therefore leaves every native loop probability identical. This makes the remaining identification question precise: the admitted records have not established which completion, if either, is their proper metric. These are distance-compatible completions, not two proven optical realizations of every raw native clock output.

For any decoder using only that shared admitted record, the worst contraction error on this pair is at least `16/3`. The formal `NativeTransverseLoops.same_record_error_floor` supplies this finite implication. At the finest deposited common proper volume, the independently integrated boosted areas differ by about `−8.12949805e-12`. This identifies an intrinsic area comparison that would distinguish them. Neither metric is declared to be the native physical metric merely because it fits the station distances.

The smallest missing **type** of query is an independently calibrated transverse proper-distance/loop or intrinsic boundary-area measurement, with a physical tangent/normal label, a common central event and a controlled shrinking proper-region family. A station label or another clock word alone does not supply those identifications. The six proper loops in the separate supplied-geometry construction are one sufficient example; this package does not claim that native head hopping implements them, or that six is a minimum number for every geometry.

This coverage result concerns the separate native proper-area interface. The supplied spherical construction retains its complete Einstein theorem chain. No additional microscopic uniqueness, time-generator or loop-instrument premise is imposed on that chain.

For `SmallBallPremises.fixedVolumeArea`, the exact missing identification is that the native records measure the fixed-proper-volume area and the contracted curvature on the same regional construction. The quantitative tower also needs one proper shrinking family with the normalized area error controlled. The loop receipt establishes a complete native clock statistic, but supplies neither that proper-volume/area map nor the needed refinement bound. It therefore closes a finite instrument-coverage question rather than silently discharging the area premise.

## Reproduction and numerical scope

From the RER root:

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=code:.
.venv/bin/python -m matched_einstein_limit.native_common_geometry.native_loop_coverage.measure
```

The default replay reads the deposited effects, checks all source hashes, completeness and positivity allowances, recalculates every stock and tangent contrast, checks the parked generator control and compares the full result to `results.json`. It does not refit the source or geometry. `--write` regenerates the effects and receipt. Development kernel caches contain decimal integers only and are keyed by the exact coefficient/generator recurrence and native source dependencies. Removing `/tmp/oph_native_loop_*.npz` forces complete polynomial regeneration.

The four meshes share the existing degree-640 integer Chebyshev recurrence. The largest time is six, so its `1e-19` four-by-four kernel bound applies to every mesh. The first-arrival renewal recursion, four retained products, survivor complements and every finite history carry rational norm-error bounds. Each deposited aggregate additionally receives `1e-13` for conversion and small-matrix pairing. The native microscopic source law, integer generator, stock construction, smooth completion and held area integrals are individually hashed. No exact floating spectral clustering or force calibration is used.

From `Lean/`:

```sh
lake build +ObserverPatchHolography.EinsteinBranch.NativeLoopCoverage
```

Both theorems have no admissions and use only `propext`, `Classical.choice` and `Quot.sound`. The formal inequalities do not claim to machine-check a native proper-metric identification that the instrument has not supplied.
