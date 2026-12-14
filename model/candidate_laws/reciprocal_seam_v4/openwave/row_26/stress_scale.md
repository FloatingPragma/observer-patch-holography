# Can the pressure correction fix the strength of the shell prediction?

**It fixes the relative source on the path. Absolute calibration still fails a joint test.** Both pulse addresses and all three nested entropy readings would use one gain. But identifying a single link with the survey length, the contact derivative with the physical trace and a single ticket with the whole bulk entropy gives incompatible gains. Even allowing the link speed to float leaves at least .1206 radians per count of unexplained response on one of two preparations.

[Observer inputs](stress_balance.json) · [Calculation](stress_scale.py) · [Results](stress_scale.json) · [Bounds](test_stress_scale.py) · [Shell test](shell_action.md)

## 2a · The improvement

Use the same [Level 4 release and reference](stress_balance.md). Compare infinitesimal unrecorded admixtures of X, Y and U into the common reference. Differences of these slopes are denoted X−U and Y−U. The [coherent preparations](score_clock.md) have identical stocks. U is the fully symmetric one. It has zero odd weight even after the isolated analyser. The two stationary comparisons give the following sums in sign units for the energy Q and longitudinal pressure S. A pressure here is an integrated momentum current.

| Difference | Q | S | Q−S | Contact response in radians per count |
|---|---:|---:|---:|---:|
| X−U | 7 | 3 | 4 | π/2 |
| Y−U | 6 | 2 | 4 | π/2 |

The action alone gives identical answers. With the pressure included the predicted shell response is proportional to 7 or 6. The [interior mark](lapse_action.md) distinguishes the contributions. For pulses at 291 and 290, a source proportional to the conserved Q would give the [observed shell slope ratio](shell_action.md) of 1.628816 for 290 over 291, including any motion of the perturbation. This is a prediction of record entropy only.

## 2b · What the spatial identification would require

Work in c = ℏ = 1. Assume the five addresses really contribute at signed radii jL, j = −2,…,2 with no omitted terms. Use one proper duration τ for a continuing count and set z=L/τ. Assume stationarity over the measured region. Assign each integrated energy variation A δqⱼ / τ, with one common positive A. The [flat-ball kernel](../rest_reference/stress.md#can-a-local-slope-already-give-an-enclosed-energy) and the [original 190-ticket instrument](regional.md) respectively give at each radius mL

    δH_ball = π zA Σ max(m²−j²,0) δqⱼ / m,
    δH_read = (3s/95) Σ max(m²−j²,0) δqⱼ / m.

Here s ≈ .55007253 is measured from the reference sign probabilities. The two separate instruments share a spatial weight by design. Equating them fixes B = zA = 3s/(95π) ≈ .00552927. The [fixed-volume mass identification](shell_action.md) with G = 1/(4η) and a constant exterior mass gives the same B. These two conditions are algebraically linked, so do not count their agreement twice.

Now test a specific additional interpretation. Assume only longitudinal stress, with no omitted support, field or transverse response. Carry the [conserved path tensor](stress_balance.md) to physical units by the same constant spacing and duration for all preparations. Integrated energy, flux and pressure in τ units then scale by A, Az, Az² respectively. Indeed the balance of energy supplies one factor of length per duration in the current. Symmetry makes that current the momentum density, and momentum transport supplies a second factor. Require that rescaling contact exposure measures this physical energy minus pressure. This last premise is open. In particular, a spatial change could affect the interaction independently of the visit duration.

    A(7 − 3z²) = π/2,      A(6 − 2z²) = π/2.

Subtracting forces z=1. Then A=π/8, so zA exceeds the required B by a factor of 71.02188. Keeping B instead, the two residuals have the form B(Q/z−Sz)−π/2. Each decreases strictly from positive to negative. The maximum absolute error is minimized where they are opposite. This gives

    5Bz² + πz − 13B = 0,    z ≈ .02287567,
    minimum maximum error = B(1/z−z)/2 ≈ .12079157.

The [interval check](test_stress_scale.py) widens s to .5500–.5501. The residual still exceeds .1206. This tests the assignments on exact simulated rates. Finite laboratory errors need separate propagation.

**Could choosing a different single ticket fix this?** On the reference-to-U change every one of the eight sign analysers loses the same odd probability p₀. Any independent normalized lottery on them, including skips, therefore has absolute entropy slope at most s p₀. The original outer register already attains this bound. Under z=1 and A=π/8 the proposed ball requires over 71 times that slope. Reweighting one ticket cannot achieve it. Repeating a chosen measurement to obtain any desired entropy would supply the normalization externally. A physical region must select its own joint records, including their correlations.

## How long would a joint record have to be?

There is also a bound that allows **arbitrary detectors**, including correlated histories. On mixing U into the reference, the outer sum of regional odds decreases by 190p₀ in ticket units. Under the joint path calibration z=1 and A=π/8 the flat-ball formula therefore requires an entropy loss slope

    h = 95π² p₀/24 ≈ 8.74620668 nats,    p₀ = 1/(1+2 exp s).

Consider any one fixed experiment on a single launch. Include its full joint outcome, including every miss. It can be adaptive. Let P and W be its outcome probabilities on the reference and U. Mixing the preparations without a retained label mixes these distributions linearly. For a finite slope W must be supported on the reference outcomes. A new outcome of positive weight gives an infinite upward entropy derivative. Let r be the largest P value and M the alphabet size. The negative derivative satisfies

    −H′ = H(P) + Σ Wᵢ log Pᵢ
         ≤ H(P) + log r
         ≤ (1−r) log[(M−1)r/(1−r)].

The last bound makes the other M−1 reference probabilities equal. A deterministic reference gives no loss. Subtract h and apply log u ≤ u/e at u = (M−1)r exp(−h)/(1−r). The excess is at most r[(M−1) exp(−1−h) − h]. Thus a loss of at least h requires

    M ≥ 1 + h exp(1+h).

This also holds as a necessary bound on the largest per-setting alphabet when averaging conditional entropies with fixed setting probabilities. It is sharp for unrestricted probability tables at the threshold, with r = 1/(1+h) and W concentrated on the peak. The actual law need not realize those tables.

The nominal minimum is **149,468 possible records**. Even allowing the bracket on s and π, [rational bounds](test_stress_scale.py) require at least 149,433. Two complete five-colour snapshots with a fixed schedule offer at most 3¹⁰ = 59,049 possibilities. They cannot supply this slope, however they are correlated. A record made only of ternary outcomes needs at least eleven of them. This lower bound concerns the alphabet of one joint record. It is neither the required number of repeated trials nor a universal tick count. Additional variable waiting times or other outcomes change the alphabet. Increasing the alphabet alone does not ensure the slope.

The test leaves open the relationship of sites to measured length, the contribution of transverse stresses and walls, and the actual bulk register of one observer's proper region. It excludes this joint identification on the specified family. It gives no evidence for a vanishing gravitational interaction.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.stress_scale"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_stress_scale"
~~~
