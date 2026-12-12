# A clock from three local order readings

**Both charged cuts predict an isolated electric action of 1/36 per free record.** Three local exchange interferometers can recover it even with an unknown initial field. On the [same-address detours](../cuts/README.md), the first rotation triples and the second fails to double.

[Reader](read.py) · [Predictions and input digests](record.json) · [Tests](test_tick.py)

## Which energy?

Use the [three contacts on each cut](../cuts/README.md#the-preparation) of release 20261203-electric-seams-v1, Level 202, shot 0. The archive gives stocks and signed changes. The timing comparisons below are commissioned predictions. On rim 38077 keep the common exterior exchange on both copies.

Let s = ±1 be the outward write on each of three links in charge thirds. The total shift d is a gradient with squared norm 3. Its isolated energy is 3/(2κ). With absolute Gauss balance the cross term depends on all inside charges Q, since E·d = sQ. The sampled totals Q = −17 and 2 give **total work changes −31/36 and −1/36** at κ = 18. The zero cut changes in the archive do not establish zero absolute flux.

To isolate the quadratic coefficient, repeat with a known extra write u. Transpose a spectator of charge +1 inside with one of charge −3 outside, walking the [listed path](record.json) and undoing every intermediate stock movement. This shifts Q by −4. The six assay stocks are unchanged. All bookings use the native exchange with the field parked. One additional 83-byte sample verifies 1360241547.

## Two parity counters per preparation

Each pair sets Z = +1 for initial order and −1 for exchanged. X is the full exchange including its link translation, and Y = iXZ. Supply coherent half exchanges, calibrated order phases and final order analysers. Split with (I−iY)/√2 on each contact. After n common free records, read X or Y separately on the three contacts. For the detour conjugate the end exchange by the booked approach and its inverse. Each path transposition restores its intermediate labels and writes the endpoint charge difference along the path. Thus disjoint endpoint exchanges commute even on overlapping routes.

Multiply the signs. For the real bank choose uniformly among the four settings with an even number j of Y readings, for the imaginary bank use odd j. Multiply by (−1)^floor(j/2). Keep every outcome. If p,q are the positive fractions,

    Gₙ = (8p−4) + i(8q−4) = ⟨∏(X+iY)⟩
       = ⟨U⁻ⁿ T† Uⁿ T⟩,

where U advances the field and T makes all three transfers. Indeed X+iY maps exchanged to original with twice the inverse link translation. Only the all-early versus all-late coherence contributes. Copying the timing choice erases it. No common quantum timing switch or field tomography is required.

## The phase that survives the subtraction

Use the [electric phase convention](../../../../../SPEC.md#declared-construction) with coefficient g = h/(2κ). The magnetic factor commutes with T. The [one-step comparison](../../../../row_14/transfer_clock/README.md#how-the-clock-reads-a-sign) is exp[−ig(2E·d+‖d‖²)]. The two-step operator is the ordered product of this factor for E₁ and E₀. Preloading adds u and (I−h²K)u respectively to E₀ and E₁, with K = C A⁻¹ Cᵀ. Thus, for m = d·u and k = d·Ku, the rotations of G with preload relative to without are

    φ₁ = −2gm,     φ₂ = −2g(2m−h²k).

This holds for any matched input, including correlations with unread fields, wherever G is resolved. A fixed additive path phase cancels. It requires a pure translation by the preload, calibrated scheduling, no further current, and no extra phase depending jointly on spectator and electrode. A new interaction of that form could mimic the rotation.

| Cut | s | Direct φ₁, φ₂ | Detour m, k | Detour φ₁, φ₂ |
|---|---:|---:|---:|---:|
| 77348–77458 | +1 | 2/27, 4/27 | −12, −1020/19 | 2/9, 514/1539 |
| 38077 | −1 | −2/27, −4/27 | 12, 50 | −2/9, −83/243 |

Directly m = −4s and k = 0. Read **3g = 3φ₁/(8s)**. The detour recovers h² = (2−φ₂/φ₁)m/k = 1/9 from the signed face sums. Neither inverse inputs the phase coefficient. The predictions use the declared h = 1/3 and κ = 18. A branch calibration such as 0 < g < π/48 and 0 < h < 2/3 suffices here. The direct rotation alone aliases g and g+π/4.

At fixed cut flux the direct contrast is one. For the displaced c5 blank the detour adds a circulation of squared norm six. The [one-step negative log contrast bound](../../../../row_14/transfer_clock/README.md#how-the-clock-reads-a-sign) is 6√12/648. Two waits multiply each modal loss by at most four since 1−cos(2θ) ≤ 4(1−cos θ). Thus contrast exceeds 0.87958. With 2²⁴ independent trials per bank the simultaneous 99% Hoeffding margin over 32 banks is ε = √(log(6400)/2²⁵). Each difference of arguments has error below 2 asin(8√2 ε/0.87958) < 0.01315. This forecasts resolution, with no new samples.

The [spherical implication](../README.md) still needs radial vacuum electrodes, reversible charging work in central units and a prompt light return between them. A free field record has no such identification here.

~~~sh
# From the research repository root. Add --full to reread the mounted sample.
m=model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.capacitor.tick
d=$(printf %s "$m" | tr . /)
python3 -B -m "$m.read" | diff - "$d/record.json"
python3 -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true "$d"
~~~
