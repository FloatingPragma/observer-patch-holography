# Do two opposite charges measure a different interaction at each transfer?

**Three momentum transfers give the same electric slope, 1/36 radian per link per count, after a separately measured exchange contribution is removed.** Treat the entire signal as electric and the apparent slope rises from .08388 to .42048. Translating a pair of otherwise identical apertures changes the signal by exactly π/12. A control adding a price only on adjacent charges passes the local calibration and fails all three transfer predictions.

[Terminal records](pair_vertex.json) · [Simulation](pair_vertex.py) · [Checks](test_pair_vertex.py) · [Single-charge comparison](held_echo.md) · [Distance phase with two lowers](interleaved.md)

## What the observers compare

Use the twelve holders in [this Level 1 order](mixed_scale.md#preparation-and-rulers), 14 to 76. The wiring and priorities are from release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. These are simulated preparations. Put one colour at position x and one lower at y among ten vacancies. These marks have charges +1 and −3 in thirds. Two held colours at 15 and 22 each supply one unit on a direct link to 14 and 76 respectively. Keep every write. Park other visits and faces. No free parameter of the [registered law](../../SPEC.md#the-local-comparison) changes.

For the directed cut after position j the outward reading along the guide is

    Eⱼ = 1 + 1[x ≤ j] − 3·1[y ≤ j].

Every cut outside the pair reads ±1. Every cut between them reads ±2, in either order. Thus the total square, including both exterior links, is 13 + 3|x−y|. At the electric coefficient χ, the relative cost has slope τ = 3χ. We infer τ from frequencies without giving the receiver χ.

Each observer records one continuing count, including waits. Active links start at positions 2, 6 and 10. The two marks can move. Use the two-site cells (2i, 2i+1), i = 0,…,5. Prepare the colour in the equal positive superposition of the even positions and the lower likewise on the odd positions. This has zero pitch on each cell register. Use the unique fluxes above in every component. At the stop keep even for colour and odd for lower. On those alternatives project onto the normalized product mode with coefficients exp(ik(i−j))/6 for positions (2i, 2j+1). This is a transfer of k to the colour and −k to the lower, modulo a turn per cell. Both marks have the same incident preparation for all three bins. The detector assumes reversible routing of positions and writes with no residual address record.

The phase of one cell translation defines the momentum unit here. The Fourier registers have six addresses each. There is no physical closing link. These are finite aperture measurements, with no asymptotic or continuum interpretation assumed. A missed parity scores zero. Its frequency is .416644 on the registered release. The other momentum bins also stay in the denominator.

## A forecast from three local frequencies

On separate copies start at (2,3) and record the swap frequency s. Electric cost is unchanged by this exchange. Then start at (2,9) and measure the frequency p of the colour reaching 3, and on fresh copies the odd exchange probability o on 2–3 including the write. Its companion waits. A hop reduces separation by one. Conservation of the active visit generator gives g = 2g o − τ p. Thus

    g = asin √s,     τ = g(2o−1)/p.

Use the short exchange branch 0 < g < π/2. The three measured frequencies .50000000, .49996645, .50884135 give π/4 and 1/36. This inference assumes the common exchange on the two contacts and the same linear slope for all separations. The next comparisons can reject that prediction.

An active move changes at least one required parity. Within the selected subspace only the stay amplitude Tᵢⱼ contributes. Put aᵢ = i mod 2 and d = sign(i−j) τ/2. At distinct cells every eligible mark moves closer for i < j, farther for i > j. The motions stay ordered. The two local rotations factor because the price is linear on that ordering. On an occupied active pair the exchange acts once with d = 0. Hence, up to one common phase,

    w = √(g²+d²),    b(d) = exp(−i(g+d)) [cos w + i d sin(w)/w],
    mᵢⱼ = aᵢ + aⱼ − aᵢ·1[i=j],
    Tᵢⱼ = exp(−iτ |2(i−j)−1|) b(d)^mᵢⱼ.

Predict the probability |Σᵢⱼ exp(−ik(i−j)) Tᵢⱼ / 36|². Direct readings propagate the complete 132-word sector. Neither the transfer bins nor the relative phases below set the two calibration parameters. This is an exploratory comparison on a known model.

| Transfer k | Predicted probability | Measured | Changed adjacency | Connected phase score Γ |
|---|---:|---:|---:|---:|
| π/3 | .00355022 | .00355022 | .00186013 | −.09785725 |
| 2π/3 | .00182272 | .00182272 | .00126366 | −.07316590 |
| π | .01887444 | .01887444 | .01807887 | −.07007948 |

## Separating the contact and the distance term

Take the reference r = (0,1) and each other address pair b = (2i, 2j+1). Supply (r + z b)/√2 at z = 1 and −i. At the stop record the sum and difference ports on these two addresses, including all their writes. Their probability difference gives Re[z conjugate(T₀₀) Tᵢⱼ]. The two differences therefore supply the complex overlap. Use its negative argument φᵢⱼ in (−π,π], with φ₀₀ = 0. All magnitudes exceed .49 and the measured phases are within ±1.81. This requires a common phase standard across the preparations and analyser. A retained path record would erase this signal.

For n equally spaced cells of spacing ℓ links define

    Γ(k) = Σᵢⱼ cos(k(i−j)) φᵢⱼ / n²,     k = 2πr/n,  r ≠ 0 mod n.

This is a Fourier coefficient of the measured phases, distinct from a Fourier transition probability. It cancels every additive phase of the form uᵢ + vⱼ on a common lift. It need not cancel physical site potentials that change the local rotations. In b(d) the phase beyond −g reverses with d, and m is symmetric. Thus this part cancels as well. The only exchange term surviving is the correction for counting an occupied contact once instead of twice. With M active sampled cells,

    Γ(k) = −τ A(k) − g M/n²,    A(k) = [ℓ/sin²(k/2) − 1]/n.

Indeed the symmetric part of |ℓ(i−j)−1| is ℓ|i−j| + 1[i=j]. Summing the finite geometric series or differentiating it twice gives 2 Σᵣ₌₁ⁿ⁻¹ r(n−r)cos(kr) = −n/sin²(k/2). The full grid has n = 6, ℓ = 2, M = 3. At each transfer the corrected estimate −(Γ + gM/n²)/A is .02777778.

**Translate the apparatus.** Repeat on cells (0,2,4), then (1,3,5). The two coarse apertures have n = 3, ℓ = 4 and k = 2π/3 per sampled cell. They alias fine pitches and are compared only against each other. The first aperture samples no active contacts and the second samples three. Γ changes from −.04012346 to −.30192284, exactly the predicted −g/3 shift within rounding. The transfer probabilities are .00167809 and .03489262. Removing the contact again gives 1/36 in each.

**Change the interaction as a control.** Add .1 radian per count when the two marks are adjacent, inside the active exponential. The adjacent calibration gains a common phase. The separated calibration never reaches adjacency. Thus all three local probabilities stay fixed. The three corrected estimates become .00673, −.00381, .02249. The negative estimate signals a failed model for that reading.

**Why single-marker calibration cannot guarantee this result.** Consider an extension of the changed rule to other inventories. Charge .1 per neighbouring colour and lower only if at least one site just outside their bond on the enrolled path is vacant. The test verifies that the condition always holds at adjacency on this release. This alternative uses one additional neighbour and serves only as a control. In a single-mark release among vacancies the pair is missing. On the fully occupied paths of the [one-lower echo](held_echo.md) and [two-marker flight](transfer_scale.md) the required vacancy is missing. Thus the added operator is identically zero throughout those sectors. Inventory-preserving measurements, even with arbitrary delays and electric shifts, cannot distinguish the two rules there. The held transfers on this release can.

## Precision and scope

Take total error ε = 10⁻⁶ per frequency with exact settings and weights. The inverse sine and ratio give errors below 1.1ε on g and 3.3ε on τ. After removal of a common phase the one-count generator error is below (6·1.1 + 11·3.3)ε by the three exchanges and eleven possible links of separation. The integral difference of unitary exponentials and the pure-input probability bound give less than .000044 including readout. Every changed-rule transfer differs by more than .00042. Each complex overlap costs at most 2√2 ε, giving phase error below 5.8ε. Since A ≥ 1/6 and M/n² ≤ 1/3, a corrected estimate costs at most 37.1ε.

The record lists the three calibration frequencies, then the 35 nonreference pairs in row order with the two signs at each of the two phases. Transfer bins are followed by the parity miss. Divide by 10¹⁰. The tests check the aperture, all directed writes, the native rotations and the error budget.

A genuine exchange interaction contributes to the measured momentum dependence. These comparisons separate that effect from the electric slope for this release. They supply no independent lightest charged mass or onset of a change in the electric coupling. A fixed number of each stock throughout this experiment also hides any common energy per stock. The result concerns an early two-charge comparison on the finite guide.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$p.pair_vertex"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_pair_vertex"
~~~
