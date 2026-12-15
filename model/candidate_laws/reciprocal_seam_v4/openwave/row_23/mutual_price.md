# What is the price of moving both charges together?

**A mobile lower reduces the mutual price of two probe charges by .00098167 radians per count on its low line.** Its high line increases the price by the same amount. Two early comparisons measure this shift, and two charge gaps on a different guide predict it. The correction stays the same whether the two probes cross four, five or seven common links. Each additional shared link still contributes 2/108.

[Port readings](mutual_price.json) · [Propagation](mutual_price.py) · [Forecast and controls](test_mutual_price.py) · [Earlier transport experiment](bias_response.md)

## 2a · What the holders compare

Use Level 1 of release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Number the holders 14,32,35,34,73,53,55,54,57,77 from 0 to 9. Supply the following follow-up on the deposited wiring.

* A is colour 1 at 0 or 9. B is colour 2 at 3 or 7, 3 or 8, or 1 or 8. Each first position is home. The two possible displacements overlap on L = 4, 5 or 7 links respectively. The observers count these from the verified reciprocal writes. They are three lengths of overlap in the apparatus.
* Hold colour 3 at 2 for field f = 0 or 6 for f = −1. One lower moves on 4–5, between 73 and 53. All other positions are vacant. Each rightward electric reading equals the cumulative signed charge in thirds. The exterior vanishes. Initially both probes are home and f is the reading on 4–5 when the lower is at 4.
* On separate copies prepare the low and high stationary lines of the lower with both probes home. At the start of the dwell compare paths 01, 10 and 11 separately against 00. A bit one moves that probe to its second position by a booked transposition, using adjacent whole exchanges out and back to restore intermediate labels. Keep every electric write. Hold for n continuing counts, activating only 4–5 each time and retaining every other electric price. Reverse the bookings. No position is read during the dwell.
* Use a balanced coherent choice of moved and home paths. At the output count the bright probability with phase 1 or −i on the moved path. Keep **both** final locations of the lower and every attempt. Twice these probabilities minus one give the real and imaginary parts of Z, the overlap with the home evolution. Define the equal mixture by averaging the two preparations' Z values.

The reference, preparations, selected matching, timing, path reversals and interference controls are supplied. The times exclude routing and analysis. These are calculated probabilities. The receipt divides each panel into stops, paths 01,10,11, phases 1,−i and input low, high. Divide the integers by 10¹².

At each stop take K = Z₁₁/(Z₁₀ Z₀₁) separately on each preparation and the mixture. K is a ratio, not a probability. Any two independent phase costs of moving A and B cancel. A phase cost that depends on **both** moves survives. A reference error that depends on both would do the same.

| f | Count 1 | Count 2 | Count 3 | Count 512 |
|---|---:|---:|---:|---:|
| 0 | .00035545 | .00098183 | .00119041 | .00098152 |
| −1 | .00035701 | .00098428 | .00118988 | .00097962 |

The table gives arg(K_low/K_mix)/n. All three overlaps agree. Shorter dwell does not simply reduce screening. A measurement at three counts gives a bigger correction than the long dwell.

## 1 · One charge predicts the correction

Put χ = 1/108 and g = π/4 as in the [registered contact](../../SPEC.md#the-local-comparison). For j probes moved, the two readings on the active link are f−j and f−j+3. Up to the mean price μ of the two lower positions including g, the active matrix and its half gap are

    H − μI = [−dⱼ  −g ],    dⱼ = (6(f−j)+9)χ/2,
             [−g    dⱼ]    wⱼ = √(g²+dⱼ²).

For any cut common to the two moves, the mixed difference in squared price is (E−2)²−2(E−1)²+E² = 2. Every other cut contributes zero. Consequently μ₁₁+μ₀₀−μ₀₁−μ₁₀ = 2χL. On the low line, use μ−w instead of μ. This gives the mutual price

    V_low = 2χL − δ,     δ = w₂ − 2w₁ + w₀.

On the high line the sign reverses. This compares the energies of the same chosen line in four placements. It does not assume that moving a probe instantly prepares the new line.

The [Level 4 holding gaps](../row_02/charged_pair/gap.md) at fields u give Δ(u) = 2(w−g) with the same local contact and electric differences per count. Δ(0) = Δ(−3), Δ(−1) = Δ(−2). Thus **both** settings predict δ = [Δ(0)−Δ(−1)]/2, between .00098167088 and .00098167100. This uses the measured price of the lowest charge-transfer line relative to packed on that matching. It assumes transfer of the local turn and count convention between guides.

## 2a · Separate a steady change from the short transient

For each moved path multiply Z_low by the conjugate phase of Z_mix. Write this as Yⱼ. The low input projected onto the moved eigenspaces gives

    cⱼ = (g² + d₀dⱼ)/(w₀ wⱼ),        sⱼ = (1−cⱼ)/2,
    Yⱼ(n) = exp(−inw₀) [cos(nwⱼ) + i cⱼ sin(nwⱼ)]
          = exp[in(wⱼ−w₀)] [1 + sⱼ(exp(−2inwⱼ)−1)].

Indeed, removing the scalar phase exp[−in(μ_moved−μ_home)] from the high input gives the complex conjugate. The average therefore supplies this scalar phase whenever Re Yⱼ is positive. Here sⱼ < .0013 and |wⱼ−w₀| < .000982, so Re Yⱼ ≥ cos(.000982 n)−.0026 > 0 through 512. In the table the phase is the argument of Y₂/(Y₁ Y₁), using the two actual single moves for the denominator. This separates the steady term nδ and two bounded oscillations.

**Use counts one and two only.** From the double move compute

    D = Y₂(2)−Y₂(1)² = −exp(−2iw₀) (1−c₂²) sin²w₂.

On the short positive branch w₀ = −arg(−D)/2. For every path put v = exp(iw₀) Yⱼ(1). Then wⱼ = acos(Re v) and cⱼ = Im v / sin wⱼ. The measured combination w₁₁−w₁₀−w₀₁+w₀₀ agrees with the independent prediction within 10⁻⁹. These early results predict the remaining phases of K_low/K_mix within 10⁻⁸ on the rounded reports.

**Independent forecast.** Even without those two stops, substitute wⱼ = g + Δ(f−j)/2 and dⱼ = sign(2(f−j)+3) √[Δ(g+Δ/4)]. The [neutral rotation interval](turn_scale.md) and the four measured gaps predict each Y up to 512 within 2.5 × 10⁻⁷ before detector errors. Across those intervals |d|/g changes by less than 1.5 × 10⁻⁸. Thus the angle between the two contact axes changes by less than 3 × 10⁻⁸ and s by less than 2 × 10⁻⁹. In the last expression for Y the common g cancels in the first factor. An error bound is n(1.2 × 10⁻¹⁰ + 2·.0013·1.201 × 10⁻⁷) + 4 × 10⁻⁹. The tests also compare the interval endpoints directly.

## 1 · A held comparison independent of the motion

The overlap length enters each evolution only through a scalar price. The reduced two-dimensional evolution depends on j and f alone. Consequently for the same launch and any dwell, even with an arbitrary initial lower density matrix,

    K(L′,n) / K(L,n) = exp[−2iχ(L′−L)n]

where the ratios are resolved. No assumption of steady motion or removal of short transients is needed. From four and five common cuts the test predicts K(7) = K(5)³/K(4)² on all seven stops. At one count the negative half angle of K(5)/K(4) gives χ on the short branch. Finite delays alone leave phase winding ambiguous.

Change one price by .002 radians per count when the reading from 32 to 35 is zero. On the two shorter overlaps only A changes this reading. Its added price cancels from K. At seven the extra cost appears only on 11. The two training quotients still pass, while the held angle misses by .002n. This is a local price control. Individual one-probe readings can also detect it.

**Resolution.** An absolute error ε per bright probability gives complex error at most 2√2 ε per Z, also on their average. All measured magnitudes exceed .876. At ε = 10⁻⁸ the held phase comparison costs at most 18 asin(2√2 ε/.876) < 6 × 10⁻⁷. For the more sensitive two-stop inversion require ε ≤ 10⁻¹⁰. Each Y then costs less than 6.1ε and D less than 19ε. With measured |D| > .00249 the w₀ error is below 3900ε. Each arccos costs below 5600ε since sin w > .70 locally. The inferred δ error is below .0000021. These are requirements on total errors including reference and preparation. There is no sampling claim.

**Scope.** The apparent coupling V_low/(2L) changes with L because one polarizable contact contributes a single correction. The extensions are passive. On this experiment an intrinsic change in price per additional cut is excluded by the ratio identity. An interaction change common to all lengths would evade it. The counted overlap and dwell do not give a physical momentum transfer. The holding gap and the [addition price](../../research/native_pairs/README.md) characterize selected charge preparations. Neither identifies the lightest free charged excitation of v4. A physical onset of running remains open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -W error -m "$p.mutual_price"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_mutual_price"
~~~
