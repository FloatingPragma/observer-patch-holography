# Do two separated uppers and one compact pair have the same recoil?

**Their signed inverse curvatures agree exactly at rest. Their phases differ by 1.85459044 radians per sweep modulo 2π.** Both follow from the same registered exchange on the high branch. An additive price per upper cancels from this comparison. No common conversion factor can turn a zero difference of these inertial coefficients into the observed nonzero phase difference. This excludes that identification on these branches and this ruler. It leaves physical rest masses open.

[Calculation](pair_inertia.py) · [Frequencies](pair_inertia.json) · [Native replay and derivatives](test_pair_inertia.py) · [Ordered modes](../calibration/INERTIA.md) · [Stationary gap and recoil control](gap_mass.md)

## A direct comparison on the guide

Use Level 202, radius 13,952, seed 2026120202, release `20261203-electric-seams-v1`. Manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Guide SHA-256 `03da570cecff0870e8c4b8ed02ee70b4f415cac409acfd4016a63592fd3b1ac3`. The chart and priority order are archival. The launches and detector readings are calculated follow-ups. Enrol all 2,048 contacts with zero electric readings, two neutral uppers and vacancies elsewhere. Every holder counts continuing records including waits. Seven matched counts make one sweep. Apply the [inverse alignment and terminal analyser](../calibration/INVARIANT.md) outside the released interval.

Use two alternatives at the same prepared total phase K under translation by a two-site cell.

* **Compact.** On indices 640–645 normalize the [ordered pair amplitude](../../research/strings/README.md#direct-construction-from-two-neighbouring-sites) from the high branch at K.
* **Separated.** On 640–644 and 1400–1404 put one independently normalized high single on each, at K/2 apiece. These two supports cannot meet in this test. Even allowing 40 inverse preparation layers, seven native layers and 40 terminal layers, each upper moves at most 87 sites.

Use fresh launches (compact + z separated)/√2 with z = 1 and i. The supports of the alternatives are disjoint at release. Read at zero or seven counts. Require an upper at index 642 (holder 1374904047) and exactly one more at 643 or 1402 (1374904046 or 1375124719). Measure the sign of the exchange of those two alternatives without copying which one occurred. A supplied implementation uses booked whole exchanges to bring the record of 1402 to 644 in order, then tests the sign across 643–644. The two levels have identical electric charge. The routing must preserve coherence and any relative phase needs calibration. Score every miss as zero.

Write a for the compact amplitude at (642,643) and b for the separated amplitude at (642,1402). The sign probabilities are |a ± z b|²/4. Their difference F(z) gives C = F(1) + i F(i) = a conjugate(b). Taking minus the argument of C₇/C₀ measures the relative phase. A copy identifying the two alternatives kills this contrast. The two end gates of the aligned sweep move either upper by at most two sites in all. Every predecessor of the tested outputs lies inside the respective prepared aperture. This makes the local phase predictions exact even though the windows themselves are finite.

## Calibrate both responses

On separate copies compare each mode against a uniform amplitude on its aperture. For each n use n+4 sites starting at 640, or a translated copy for the distant single. Use z = 1, −1, i, −i on the mode in the normalized sum of uniform and z times mode. Record all n consecutive occupations starting two sites in, their two-site translation at release and the original coincidence at seven counts. Weight each probability by the squared launch norm and conjugate(z)/4 and sum. Ratios to the first complex answer give the cell and sweep multipliers. All launches and normalizations are supplied. These local controls use a uniform reference. The joint sign experiment above directly measures the relative phase between the moving alternatives.

| K | High pair | Twice high single at K/2 | Direct principal gap | Low pair |
|---|---:|---:|---:|---:|
| 0 | 1.85459044 | 6.28318531 | 1.85459044 | delocalized limit |
| π/24 | 1.85244993 | 6.28104423 | 1.85459101 | .00214050 |
| π/8 | 1.83542135 | 6.26397029 | 1.85463637 | .01916908 |
| π/4 | 1.77916316 | 6.20704645 | 1.85530202 | .07542727 |
| π/3 | 1.72269405 | 6.14911031 | 1.85676904 | .13189639 |

Values are radians per sweep. The second phase column adds two individual high phases on [0,π]. The joint comparison determines only the gap modulo a full turn. Opposite kicks give the same gap.

Let Eₙ(K) denote the high frequency, gₙ = atan(1/n). The [contact identity](../calibration/INERTIA.md#the-same-exchange-fixes-the-two-frequencies) gives

    Eₙ(K) = 2gₙ + 2 asin(cos(K/2) / √(n²+1)),
    n = [cos(Eₙ/2) + cos(K/2)] / sin(Eₙ/2).

The second line recovers the orders 1, 2 and 3 from the measured ratios independently at each chosen phase. Both signs before the cosine and arcsine reverse on the low branch. The formula uses the given mode family. It is a consistency check on previously specified orders. Expansion around zero gives

    Eₙ(K) = 4gₙ − K²/(4n) + (n²+3)K⁴/(192n³) + O(K⁶).

The curvature of E₂(K) and of 2E₁(K/2) is −1/4 in both cases. Splitting the kick equally keeps the two identical distant responses at equal group velocity. Their signed inverse curvature for total K and that of the compact mode are both −4 sweeps per squared cell, or −7 continuing counts per squared site. The direct gap on its continuous local branch is

    E₂(K) − 2E₁(K/2) + 2π = 4 atan(1/2) + K⁴/512 + O(K⁶).

Thus an integer choice of sweep alias cannot restore the proposed equality between a rest phase difference and a common constant times the signed inertia difference. The coefficients describe band maxima. The positive curvature of the low pair at small K gives +4 in the cell convention, but the chance of fitting that family into any fixed aperture tends to zero. The high pair has adjacent probability .8 at rest. For the high settings here 0 ≤ t ≤ 1 in the ordered amplitudes, so the [tail ratio](../../research/strings/README.md#finite-relative-norm) is at most t²(1−t)² ≤ 1/16. Nearby high packets therefore remain compact in relative distance on the alternating extension. The finite test checks local phase and recoil. It does not measure an infinite lifetime.

## A second ambiguity at the same stationary frequency

The earlier [D against R comparison](gap_mass.md) at zero kick and a compact high triple against a uniform three-upper reference have identical phase ratios. Indeed atan(1/2) + atan(1/3) = π/4, so π − 4 atan(1/2) = 4 atan(1/3). This degeneracy concerns a frequency alone. Individual stock counts already distinguish these preparations.

Apply the same measured relative translation phase K, moving R at −K in the first experiment and the high triple at K in the second. At π/8 the frequencies are 1.30617130 and 1.27420596. The difference grows as 5K²/24 near zero. The sign of the first curvature comes from kicking the reference. No coherent comparison of different inventories is needed.

## Resolution and replay

Assuming calibrated preparation and routing, an absolute error ε on each joint sign probability moves C by at most 2√2 ε. The minimum |C| exceeds .062. For ε = .000005 the error on the change of gap between two kicks is at most 4 asin(2√2 ε/.062) < .000913. The predicted change from zero to π/3 exceeds twice this error. The local uniform comparisons have error at most 2ε on each complex sum. With the previous D–R visibility .0029 and triple visibility .056 as floors, the two-frequency difference error is below .00726. These are precision requirements. No instrument acquisition or absolute energy calibration is claimed.

The tests propagate the entire two-arm preparation through inverse alignment, all seven native layers and the analyser, then route the terminal port. Symbolic derivatives check the equality and the first unequal term. The calibrated dispersion and sign records do not identify either arm with a catalogue species or determine a conserved work equivalent.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$p.pair_inertia"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_pair_inertia"
~~~
