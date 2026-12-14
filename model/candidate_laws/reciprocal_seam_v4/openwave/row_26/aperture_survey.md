# Can the guard journals supply an independent area survey?

**The timing signs alone rule out one direct flat ruler, even with arbitrary clock calibrations.** On a direct round interpretation with equal proper ticks they also bound the range of areas at fixed volume. The range is too small for the full six-owner completion law at the Planck calibration. Waiting for a signal can invalidate the direct interpretation.

[Bounded replay](aperture_survey.py) · [Two receiver tables](aperture_survey.json) · [Independent checks](test_aperture_survey.py) · [Area premise](code_stationarity.md) · [Nested receivers](nested_opening.md)

## 2a · Which records reach which observers?

Use the [inherited primary journals](../../SPEC.md#protected-records), Level 202, release `20261203-electric-seams-v1`. The replay reads 106 local rows on both original cuts. Their loads and enrolled slots agree. The [two manifests](code_stationarity.md#1-and-2a--a-positive-result-before-release) and the extracted rows are in the receipt. Add 1597170000 to each displayed address. After the first home entry, count successive renewals on each receiver's own clock. Use these two cyclic lists.

    3349 3357 3354 3365 3373 3370
    3349 3370 3371 3369 3322 3323 3320 308 352 328 3348 3351

The first includes both guards and the private exterior receiver. The second crosses the birth 3349–3351 and guard 3370. The archived opening in [owner order](nested_opening.py) is 202102. On fresh copies substitute each of the twelve accepted openings at the six named homes, keeping the enrollment fixed. The comparison uses the primary journal alongside the opening labels. It adds no free motion or elapsed-time assumption between birth and reception.

In each list of 2n stations, the report k places away first arrives at entry k for k ≤ n in either direction. At every entry 1 through n−1 **each adjacent station actually supplies a new report** from its immediately preceding version. The receipt gives arrival and supplying slot by receiver row and origin column. Both are invariant across openings. The extra readings extend the [31-event chart](../../../reciprocal_seam/openwave/row_26/rim_capacity/README.md#give-the-causal-decoder-even-the-surveyed-radii). That chart did not test these intermediate entries. The two lists were selected on the wiring, and the repeated truncations check the same preparation.

## 2b · What would direct reception imply?

Test a static, reciprocal optical distance d between fixed stations. Require that a recorded supply travels at most the elapsed coordinate time, with c = 1. Additionally, **absence** of an opposite home report at entry m = n−1 must mean insufficient time for a direct signal. This second assumption is stronger than [causal relaying](../row_27/positive_order.md).

Allow arbitrary strictly increasing local clock assignments. Let Tᵢ be the elapsed optical time from home to m at station i. Each adjacent pair can alternate m actual supplies, starting at either end. Adding the two causality inequalities cancels the epochs. Adding the two opposite misses likewise gives

    2m d(i,i+1) ≤ Tᵢ+Tᵢ₊₁,      d(i,i+n) > Hᵢ = (Tᵢ+Tᵢ₊ₙ)/2.

For Euclidean positions let vᵢ point from i to i+n. Even allowing the opposite lower bound to weaken to (1−ε)Hᵢ with 0 ≤ ε < 1, the triangle inequality gives

    |vᵢ₊₁−vᵢ| ≤ (Hᵢ+Hᵢ₊₁)/m < (|vᵢ|+|vᵢ₊₁|)/(m(1−ε)).

The left side divided by the sum of lengths is at least the sine of half the angle between the vectors, by squaring. The vectors turn from v₀ to −v₀ in n steps. Some angle is at least π/n. Thus (1−ε)m sin(π/(2n)) < 1. Both lists exclude ε = 0 in **every** Euclidean dimension. The long one requires ε > .22725. This also bounds any Euclidean comparison where the upper limits for adjacent distances are kept and the lower limits opposite are reduced.

**Timing control.** At equal unit intervals the long list would require more than 1.13629 ticks of allowance on at least one opposite miss. Place a regular planar twelve-gon of side one. The distance k places away is dₖ = sin(kπ/12)/sin(π/12). Add delivery latency max(0,k−1+.0001−dₖ). Every direct arrival now lands in its observed bin, with maximum delay below 1.1364. This reproduces the long list's first-arrival thresholds. The full history of which neighbour supplied each report was not matched by this timing control. It illustrates the ambiguity of interpreting a miss. Ordinary multi-hop forwarding already has a reason to wait.

## A finite size bound without fitting the entropy

Suppose instead the stations are fixed in a round three-sphere with shortest optical distances. Use equal optical increments, keeping arbitrary home epochs. In units of one light-tick each adjacent distance is at most 1 and opposite distances on the long list exceed 5. Its curvature radius R obeys

    5/π < R < 2.027.

The diameter gives the lower bound. In the Euclidean embedding the chord lengths are 2R sin(d/(2R)). Apply the same angle argument to the chords. For x = 1/(2R) it requires sin(5x) sin(π/12) < sin x. The quotient sin(5x)/sin x = 5−20 sin²x+16 sin⁴x decreases on 0 < x < π/10. The rational check rules out R ≥ 2.027. This uses no loads or material energies. For a control on the long list alone place twelve regularly spaced points on a latitude circle of Euclidean radius R min(1,sin x/sin(π/12)) in the sphere. The tests recover every threshold at R = 1.61, 1.9 and 2.02629. This does not assert a fit to all other stations.

## A separate clock test at the second birth

**The complete round interpretation fails on extending the survey to the second birth.** Withhold the comparisons between 3320 and each of 3354 and exterior receiver 3359. Compare their journals through entry four. The first pair have just three common origins, 3348, 3371 and 3374. The second share 3348 and 3371. Every common report first appears at entry four on **both** sides. Thus the reciprocal thresholds are eight. A shorter route would have a midpoint origin within four steps of both with at least one earlier appearance. The [renewal theorem](../../../reciprocal_seam/SPEC.md#renewal-of-an-observer-record) guarantees the intervening entries exist. This test derives the threshold from overlap. It requires no direct eight-step probe.

With the same direct interpretation the two misses through seven imply distances above 7. But π R < 6.37. This mismatch uses neither the area law nor a gravitational source. Even if every optical increment lies within 2.3% of one unit, rescale by the lower bound .977. Then each adjacent distance is at most h = 1.023/.977. Opposite distances exceed 5 and the withheld distances exceed 7. Thus x < π/14. The necessary chord ratio sin(hx)/sin(5x) must exceed sin(π/12), but already fails at π/14. This ratio increases with x since t cot t decreases on (0,π).

## Compare with the six-owner area requirement

Use **only the long list** for an independent test, without the withheld misses. Assume an ultrastatic realization so the optical slice measures proper lengths, with one light-tick ℓ the same on all preparations. For each opening allow its **own** R in the above interval. In that same geometry represent the six-owner region by a proper round ball of angular radius θ ≤ π/2, of common volume across openings. The twelve surveyed stations need not all lie inside it. In units of ℓ,

    V = π R³ f(θ),     f(θ) = 2θ−sin(2θ),     A = 4π R² sin²θ.

**At any common V the area spread is below 10.8.** Indeed dA/dV = 2 cot θ/R increases with R at fixed V. The sign of this last derivative is that of 3f−4 sin³θ cos θ, zero at zero with derivative 16 sin⁴θ. Starting from zero area, the gap between radii u ≤ r thus increases with V and with r. Bound it at r = 2.027 and at V = π²u³, the hemisphere for u. Writing z = u/r, the bound becomes

    4π(r² sin²θ − u²),      f(θ) = π z³.

Its derivative in u is 8πu[(3π/4) z cot θ−1] < 0. At u = 5/π the angle lies between 1.139 and 1.140. For z ≤ .9 use the lower angle bound with z ≤ .9, and for z > .9 use θ > 1.3. The upper angle bound at u = 5/π gives the quoted spread. The tests enclose the trigonometric estimates by rational Taylor sums.

For the [linear expectation test of G4](code_stationarity.md#1-and-2a--a-positive-result-before-release), admit all transfers of probability among these openings at fixed proper volume. Then ηAᵢ−ln dᵢ must be constant. Openings 020020 and 020121 have respectively 1 and 25 guard completions. Reading the full boundary multiplies both counts by four. With the additional [Planck clock](../../../reciprocal_seam/CLOCKS.md) and [ordinary area calibration](../../../reciprocal_seam/openwave/row_26/rim_capacity/README.md#how-the-oph-theorem-forces-the-observer-readings) ηℓ² = 1/4, the required spread is at least 8 ln 5 > 12.87. Even the best common offset misses one of these two scores by more than .259 nats. This uses derivatives at the full-support reference, without assuming finite entropy differences equal first variations.

The test excludes that joint calibration. It does not exclude the much smaller held agreement slope alone, a volume constraint ruling out the transfer, a general lapse or spatial geometry, or an area response outside the linear per-opening model. With only enrolled propagation the opposite misses need not bound light at all. Neither clock calibration nor proper area nor attraction follows from these journals alone.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.aperture_survey" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_aperture_survey"
~~~

Omit `--mounted` for a replay of the deposited rows.
