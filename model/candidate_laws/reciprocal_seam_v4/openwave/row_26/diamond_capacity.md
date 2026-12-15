# Can observer 0 count out the volume of a ball?

**Three nested intervals exclude a direct count of commits in the consultation order as the four-volume of static de Sitter diamonds.** At least one relative error reaches 72.94%, for every horizon radius, tick unit and common volume per event. A calibrated four-volume would still need a local time comparison to give the proper volume and area of a resting ball. There is a short reconstruction if that comparison becomes available.

[Journal counts](diamond_capacity.json) · [Reader](diamond_capacity.py) · [Controls](test_diamond_capacity.py) · [Static clock comparison](../row_28/static_marks.md)

## 2a · Which events can the observer count?

Use observer 0, offset 1597151118, on the Level 202 primary shared by v3 and v4, release `20261203-electric-seams-v1`, seed 2026120202. Its first home is zero on its clock. The [two archived prefixes](../../../reciprocal_seam/runs/) at radii 2,582 and 3,000 agree on every shell through 2,582. The receipt gives the release manifest and journal SHA-256 digests. The manifest hashes identify the archived runs. The reader independently checks the deposited journal bytes against their journal hashes. These are nested cuts of one history. The later seven-holder colour trials are separate experiments.

Use the [previous-version dependency order](../slice202/ranges.md#the-full-dependency-order-on-seven-histories). Each event is one holder's commit, including its home. Include every enrolled consultation, also those that did not win a particular report. Let n(d) be the number of distinct origins whose home observer 0 first receives at its count d. For the inclusive interval between its counts 1200−s and 1200+s,

    C(s) = Σ_{d=0}^s n(d) [2(s−d)+1].

Indeed first receipt d gives the shortest enrolled distance. The version j of that origin belongs to the interval exactly for 1200−s+d ≤ j ≤ 1200+s−d. Along either shortest path the remaining steps can use local predecessors. The upper tip lies strictly before the first possible halo report, which ensures the required intermediate versions exist. This reconstructs the interval from the journal and the read law. No global epoch or count of winning suppliers enters it.

| Half duration s in record ticks | Observer 0 endpoints | Commits C(s) |
|---:|---:|---:|
| 8 | 1192, 1208 | 456 |
| 64 | 1136, 1264 | 243,531 |
| 1024 | 176, 2224 | 1,038,947,815 |

## 2b · A test at all static de Sitter radii

Test three assumptions together. Observer 0 lies at the centre of a static patch with constant proper duration per record. The assigned intervals correspond to the full causal diamonds there. One event weight w > 0 converts their counts to proper four-volumes D(s), with error measured relative to D(s). Use central light ticks throughout. An unknown constant density, clock unit and horizon length are all allowed.

At central optical radius a the lapse N is sech(a/L) and the areal radius is L tanh(a/L) for horizon length L. The proper radial element is N da. The allowed optical time width is 2(s−a). Integrating once by parts gives

    D(s) = 8π L³/3 ∫₀ˢ tanh³(a/L) da.

For x ≥ 0, x−x³/3 ≤ tanh x ≤ x by integrating 1−tanh² x. Write b = 64/L.

* If b ≤ 1/2, the integral to 64 is at least 5/6 of its flat estimate. Indeed tanh³ x ≥ x³(1−x²) on that interval. Hence D(64)/D(8) ≥ 8⁴ × 5/6 = 3413⅓. The count ratio is 534.0592. The flat limit also lies on this side.
* If b > 1/2, the integral to 64 is at least its value for b = 1/2 by monotonicity. This lower bound is 64 × (1/2)³ × (5/6)/4. The integral to 1024 is at most 1024. Thus D(1024)/D(64) ≤ 614.4. The count ratio is 4266.1830.

If |wC−D| ≤ εD on all three, a predicted and observed ratio differing by a factor f ≥ 1 require ε ≥ (f−1)/(f+1). Even the weaker case forces ε ≥ 1312949/1800011. The [controls](test_diamond_capacity.py) accept exact flat and static de Sitter volumes. This is a finite calibration check. It does not exclude a curved description of the records, a different marker population, or nonuniform clock rates.

The [paper's count clock](../../../../../paper/tex_fragments/SOURCE_COUNT_CLOCK.tex) and [flat limit in Lean](../../../../../Lean/Geometry/FlatDiamondNormalization.lean) require a controlled volume correspondence. These journals count commits on the enrolled network. A density of independent events per proper four-volume has yet to be established on this source.

## 2b · What would suffice for matched balls?

Grant calibrated diamond four-volumes on a regular static spherical neighbourhood in each preparation. Normalize the central lapse to one, let a be half the central prompt radial echo time and let A be the proper area of the shell. Require direct radial rays without shortcuts and stationary clocks. The metric in this chart is N(a)²(−dt²+da²) + A(a)dΩ²/(4π). One independent lapse profile N from matched local clocks now suffices. With X(s) = D″(s)/2,

    D(s) = 2 ∫₀ˢ (s−a) N(a)² A(a) da,
    X(s) = N(s)² A(s),    A(s) = X(s)/N(s)²,
    V(s) = ∫₀ˢ X(a)/N(a) da.

At spacing h the central second difference divided by two estimates X. Errors at most ε on each D and |X″| ≤ M cost at most 2ε/h² + Mh²/12 by the triangular averaging kernel. Divide the resulting positive enclosure by independent lapse bounds squared for A, or by lapse bounds and integrate for V. Account separately for any shell interpolation and clock errors. A single unknown positive multiplier shared between both preparations preserves equal-volume matching and area ratios. Testing the magnitude in entropy units still needs an independent area calibration.

**Even every concentric D(s) leaves a false match possible.** Use 0 ≤ a ≤ 1, write f = 1+t h(a), N = 1/f and A = 4πa² f² with |t| ≤ 1/10. These are regular static metrics with the same central clock and all the same central diamond volumes 2πs⁴/3. In particular,

* h = a²(1−a²) fixes the rim area and rim clock while V(1)/(4π) = 1/3+2t/35.
* h = a²(a²−5/7) fixes the volume while A(1)/(4π) = (1+2t/7)².

The first comparison also rules out supplying just one endpoint clock. Neither construction requires an Einstein equation. Angular measurements, other centres or independent field equations could distinguish the alternatives.

For [fixed-volume stationarity](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean), use a matched region and an independently common area coefficient before comparing a material entropy change with the opposite area term. The calculation above supplies a conditional way to identify both geometric inputs without a separate measurement of gravitational attraction. The archive does not supply the required marker calibration, lapse profile or matched material change. [Bisected diamonds](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/BisectedDiamonds.lean) use different moving clocks to test null curvature.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.diamond_capacity"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_diamond_capacity"
~~~
