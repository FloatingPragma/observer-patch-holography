# The change of cell phase at a single arrival

**A sharp launch and a single receiver suffice.** Changing which end launches the other charge changes the measured phase per two-home translation by **2/9 radian in one sweep**. Reversing the flight reverses the sign. The start, stop and receiver stay fixed within each comparison. That eliminates the need to subtract phases at unequal elapsed times.

[Rates](dwell_kick.json) · [Full propagation](dwell_kick.py) · [Checks](test_dwell_kick.py) · [Unpulsed flight](phase_flight.md) · [Independent two-lower recoil](folded_price.md)

## 2a · What the three holders do

This is a calculated follow-up on the [twelve Level 4 homes](price_distance.md), seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Use the same compensated preparation, electric writes and field choices f=0,−1 as the unpulsed flight. Both charges move. Sites are labels in path order. Each holder counts from the matched release, including waits.

| Direction d | Colour 1 launch | Middle | Receiver |
| --- | --- | --- | --- |
| +1 | 4 (3028) | 5 (3031) | 6 (3030) |
| −1 | 7 (2985) | 6 (3030) | 5 (3031) |

Start the lower at 0 (2967) or 11 (2986). At count two the three named sites in each row apply phases (0,φ,3φ) locally on colour 1 only. These calibrated diagonal pulses are supplied apparatus. They preserve the electric labels. At count four the receiver records colour 1, yes or no. On fresh copies use φ=2πj/7 for j=0,…,6. Neither launch superposition nor a readout of the other charge is needed.

On every successful route the colour made exactly two forward moves and two successive stays. A backwards move would require an earlier stay to reverse direction, losing at least three forward steps. A single stay between moves would reverse the second move. The three choices of where to stay twice therefore occupy distinct sites 0,1,2 **within the table row** at count two. If their terminal amplitudes including unresolved lower outcomes are vectors aᵣ, the hit rate is

    p(φ) = ‖a₀ + exp(iφ) a₁ + exp(3iφ) a₂‖².

The seven-point Fourier coefficients at frequencies 1,2,3 give C₀₁,C₁₂,C₀₂, with Cᵣₛ=⟨aᵣ,aₛ⟩. All six signed differences of 0,1,3 are distinct modulo seven. Seven rates suffice and are necessary for this unrestricted linear recovery of a constant and three complex coefficients. Recording which intermediate site carried the colour and discarding that record would erase all three fringes.

## Two predictions at the same stop

While the charges stay on separate bonds in a fixed order, the linear flux price change for moving the colour right is Δ=−(1+2f)/108 with the lower on the left, Δ=−(7+2f)/108 with it on the right. All three successful routes satisfy this condition with the end launches. For instance the lower from 11 can reach 8 before the fourth visit. The rightward routes then touch at most 5 and 6 on that visit. The opposite end and direction obey the reflected bound.

The two forward bond factors are common to all three routes. At any dwell the two stay factors after removing the bond midpoint phases are complex conjugates with product 1−b², where b² is the sharp one-step move probability [derived here](phase_flight.md#why-the-second-distance-doubles-the-phase). The two extra midpoint prices rise by 2dΔ when the dwell advances one home. The other charge has the same evolution on all three alternatives, hence

    aⱼ = exp(i j θ) a₀,    θ = −2dΔ,    ‖a₀‖² = H = [b²(1−b²)]².

| Rightward flight | θ from either short comparison | Cell phase arg C₀₂ |
| --- | ---: | ---: |
| Lower 0 | .01851852 | .03703704 |
| Lower 11 | .12962963 | .25925926 |
| Lower 0, f=−1 | −.01851852 | −.03703704 |
| Lower 11, f=−1 | .09259259 | .18518519 |

* **Signed impulse.** Subtract lower 0 from lower 11 on the short phase branch. The two short comparisons give d/9 and the cell gives 2d/9. The [two-lower price](folded_price.md) w=1/3 predicts d w/3 and 2d w/3 using the registered charges. Both f settings give the same connected result. The inferred coefficient is 1/108 in each comparison.
* **Held terminal rates.** Set phases (0,λ,2λ) instead. Use w/36 from the other preparation in place of 1/108 in Δ, and take λ=−θ plus 0, 2π/3 or π. The hit predictions are 9H, 0 and H. The independent sharp first arrival after two counts in [the earlier experiment](phase_flight.json) gives b⁴. Predicted and replayed rates agree within 2×10⁻¹². With the lower at 11 and f=0 the rates are .56249985, 0 and .06249998. This cancellation uses calibrated pulse offsets.

A common positive gain and additive background per seven settings leave each angle unchanged. Unknown local pulse offsets also cancel in the **end difference** if stable across the end launches. With ideal gains |C|>.062. Absolute errors ≤10⁻⁵ per rate imply end-difference errors ≤2 arcsin(10⁻⁵/.062)<.00033 radian. This is a sufficient tolerance, with no finite sample precision asserted.

## What kind of momentum?

Let T translate the colour and its matching electric writes two homes right, leaving the lower in place, and let F be an unpulsed A then B sweep. In the interior separated region the active links recur under T and each visit's generator gains 2Δ times the identity. Thus

    F T = exp(−4iΔ) T F.

The test checks this equality directly on both inputs of cell (4,5) with each end launch, including every lower outcome. The phase on the right is precisely the measured rightward C₀₂ phase. Consequently a translated copy with input amplitude ratio exp(ik) acquires the ratio exp(i(k−4Δ)) under propagation wherever this translation law holds. This is a change of phase per material cell modulo a turn. It is insensitive to a constant momentum origin and to a spatially uniform scalar price at each visit. No periodic extension or three-dimensional coordinates enter the measurement.

**Failure control.** Move the lower to 9 (2991) on the rightward flight. Now it can share a contact with the colour. The nominal held dark rate rises to .01568. Even with the electric term removed in a separate changed-law control the cell angle is .141897 radian and |C₀₂| falls below .89 |C₀₁|. Exchange near another charge can mimic an electric impulse.

**Scope for 13, 15 and 23.** A preparation-dependent static gradient can imitate the separated result. The two lever arms measure one impulse. The programmed ramps analyze it. No change of intrinsic coupling with independent physical momentum transfer or lightest charged threshold follows. A regraduation of the clocks, including the [logarithmic comparison on the equal-charge guide](../row_28/guide_spectrum.md), leaves all same-stop comparisons intact. The experiment does not fix proper duration, the physical length of a cell, a [rest-energy zero](../rest_reference/README.md) or work needed to separate a bound preparation.
