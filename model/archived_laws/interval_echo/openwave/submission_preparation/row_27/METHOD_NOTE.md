# Row 27 · One geometry for clocks, rays and material probes

OpenWave asks for local curved-metric phenomena, including light bending, gravitational redshift or Shapiro delay. The nominated M10.4 process is Interval Echo at `09f062f77f7f540f2783f128ae6314c5d8b818ea`. The [clause audit](../GRAVITY_CHECKLIST.md) records the official untested mark and the distinct source preparations. This full-credit preparation is on HOLD.

**Scope:** Numerical and finite-theorem results on the specified native observer instruments and pressureless spherical material. Native source identification and material propagation are distinct from proper curvature, photon propagation and a physical gravitational coupling.

## The Einstein chain and its optical consequence

The finite argument compares what observers record on the same proper regions. A saturated generalized-entropy bound forces stationarity at fixed volume. Bulk entropy and boundary area then constrain the independently measured stress and curvature through ten timelike comparisons. A compatible refinement gives one Einstein geometry. The light, clock and material actions must couple to that same metric before its null paths and proper-time ratios predict their joint observations.

| Step | Numbered result in the gravity paper | Evidence and physical input |
| --- | --- | --- |
| Forced area response | Theorems 2.1 and 2.2 | The same entropy, proper volume and ordinary area calibration |
| Tensor reconstruction and limit | Theorem 3.1 and Corollary 3.2 | Three bounded comparisons, ten directions, common source and proper-ball refinement |
| A complete spherical source | Theorem 4.1 | Independently weighed dust, permanent clock pairs, shell metric and the analytic regional estimates |
| Source change at ordinary coupling | Theorem 6.1 | The independently measured contribution belongs to the same total action stress |
| Static exterior and light records | Section 5 and Proposition 5.1 | Empty spherical exterior, common optical metric, independent mass and clock/radius units |

The [shared explanation](../EINSTEIN.md) and [compiled reference map](../GRAVITY_THEOREMS.json) give the exact Lean declarations and analytic steps. The Einstein equation constrains the metric; identifying which physical signals follow its null geometry is an explicit matter premise.

## Held spherical optical predictions

Ordinary free fall calibrates the pressureless source's coupling. With all calibration fixed, the held coincidence stock predicts bending 0.31292047 rad, excess radar time 0.78721815 and received/emitted frequency ratio 0.9604420751. The ordinary clock ratio is 0.9780192938. The same enclosed mass is recovered by five release radii. The source and ray equations use the prescribed spherical geometry.

Changing the angular light law while retaining radial clocks and propagation changes the held bending to 0.1747258 rad and the delay to 0.46321928 on the first ray. That control tests whether the optical and material readings share the same supplied metric. The ordinary calibration fixes the gain before the held comparison. [Independent ray and clock replay](replay.py) · [Source tickets](lens_records.json) · [Numerical output](results.json)

## Native two-frequency clocks and a material pulse

The instrumented native board has a five-port material clock with two gaps (5 − √5)/4 and (5 + √5)/4 in exchange units. Their ratio is irrational. At appointment 16, both complete complex fringes retain their exact source-free reference values, while the through-probability of the material pulse changes by −2.662143543864951 × 10⁻⁶.

For a proposed common random elapsed time τ, the measured cosine deficits are nonnegative. An exact zero mean of each forces each deficit to vanish almost surely. The two irrationally related recurrence periods then require τ to equal the appointment almost surely. Gravity Proposition 6.2 states this result. Its checked declarations are `TwoFrequencyClock.common_random_time` and `five_port_random_time`. This excludes that common-time explanation for the material change.

Finite precision requires its own timing domain. Arbitrarily late near-recurrences make a bound on lateness necessary for the stated quantitative discriminator. On |τ − t| ≤ 1, the sufficient upper-frequency cosine-deficit precision is below 3.7598323 × 10⁻¹², together with resolved material counts and a fixed fresh reference. A local material interaction or path-specific scattering can change the pulse independently of both clock phases. [Clock proof](../../reverse-engineering-reality/Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean) · [Native instrument and bounds](clock_test.py)

## Premise closure and reproduction

On the faithful native 80-cell source, 31 retained return-time bins predict
all 25 pixels for each of two material probes across seven held preparations.
The largest probability discrepancy is 1.434 × 10⁻¹³ against the stated
calibration and arithmetic bounds. Two positive source preparations share
all twelve mean radar ranges but differ by about 9.999 × 10⁻⁵ in a timestamp
probability and 1.4183 × 10⁻⁴ in a pixel. The full timing records resolve
this source ambiguity. A fixed decoder fails under the contrast-four
alternative. Gravity Theorem H.1 and Proposition H.2 prove the finite
prediction and obstruction; the calibrated images are material records,
with no proper-metric or physical-G identification inferred from them.
[Shared source, bounds and replay](../../reverse-engineering-reality/code/matched_einstein_limit/native_common_geometry/README.md)

This is an 80-cell comparison within the native law family; it has a different
preparation and carrier size from the adopted 20-cell M10.4 pair assay.

The geometric ambiguity has a measurable form. Two smooth spatial geometries reproduce the fifteen projected station ranges and the centered rest-ball areas. They give different curvature to a moving observer. In that family six differently oriented proper loop clocks distinguish the geometries. At radii from 1/128 to 1/1024 their reconstructed difference converges to 32/3. Identifying such transverse length measurements on the native carrier would test the missing proper-area information. [Loop records, finite errors and formal statements](../../reverse-engineering-reality/code/matched_einstein_limit/native_common_geometry/transverse_loops/README.md)

For a full native gravitational interpretation, observers need independent source mass, exterior proper clocks and light preparations whose records are predicted by one reconstructed metric. The native pulse experiment measures another material interaction. Its same-source stress and optical identification require their own evidence. The spherical experiment establishes the optical predictions on its specified light and matter laws.

From `oph-meta`, run the complete finite native and spherical comparison and the paper-reference check.

~~~sh
python3 -B openwave/row_27/replay.py
python3 openwave/check_theorem_links.py
~~~

All outcomes are model-exact or simulated as specified by the producer. These are known-result replays, with the declared source, ordinary calibration, interval bounds and changed-law controls retained in the [design](DESIGN.md) and [filing assessment](CHECKLIST.md).
