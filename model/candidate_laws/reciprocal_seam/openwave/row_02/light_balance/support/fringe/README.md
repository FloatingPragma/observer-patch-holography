# What can the two ends learn by undoing one repair?

**The two ends can separate a stationary energy change from radiation without measuring the light.** After one and two waits they count how often the repair reverses, at two settings each. This predicts both rates at a third wait. Moving another negative charge reverses the sign of the stationary change. The radiated work stays at 1/14.

[What an energy supply would have to cover](WORK.md) · [Design](DESIGN.md) · [Rates](counts.json) · [Detector and decoder](measure.py) · [Finite algebra](Decoder.lean) · [Independent checks](test_measure.py) · [Electrical comparison](../ringdown/README.md)

## Preparation and detector

At footprint 79044661257994 add 1553752000 to the short addresses. A is 664, H is 688, B is 667. Use release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. In [the archive](../medium/README.md), A starts double, H and B vacant and 968 upper. A meets H first. The archive records zero transfer. The tests here use **fresh copies**, each with the stationary gradient and c5 fluctuations on the three loops. Give B priority instead for the alternative contact. [Moving the vacancy](../branches/README.md) gives the same field preparations by a different route.

Keep both collar coins coherent. The outcomes either keep the negative at A or deliver it to the neighbour. After n matched field records on their own clocks, the ends [undo the comparison](../../../../row_04/capture/PROOF.md#six-inputs) using the c1 inverse on the pair, link and collar. Count returns to the original input, including failures in the denominator. On separate copies first multiply the moved alternative by −i. The two success probabilities X and Y give C = (2X−1) + i(2Y−1). Keeping a record of which end held the charge destroys this signal. A coherent inverse, phase setting and the [c3–c6 calibrations](../../../../../SPEC.md#declared-construction) are supplied.

| A to H | X | Y |
|---|---:|---:|
| One wait | 0.99418133 | 0.50196105 |
| Two waits | 0.98133597 | 0.51273673 |
| Third, predicted | 0.97072682 | 0.53375018 |
| Third, simulated | 0.97072682 | 0.53375018 |

The simulation advances each oscillator in 16 number levels and projects the four signed terms back onto the original column. For the reported rates a second calculation contracts those same 16 levels with 45 decimal digits before rounding to 14 places. The unshifted arm stays in the ground state, so the cross term needs only the return amplitude in each mode. The full projection and this contraction must agree within $2\cdot10^{-14}$. The independent check uses the untruncated overlap and recomputes stationary prices from the cut equations. The earlier field prices were known. Only the first four probabilities enter this prediction.

## Inverting the rates

Write Δ for the stationary price of the moved outcome minus the unmoved one, h = 1/3. The [displacement formula](../../../dressed_charge/PATH_CLOCK.md#full-field-calculation) gives, for mode populations q and turns θ,

    Cₙ = exp(−inhΔ + Σ qⱼ (exp(−inθⱼ) − 1)).

Rotate each displaced vacuum through n turns and take its overlap with the initial displacement. Common phases cancel. Let Dₙ = −log |Cₙ| and φₙ = arg Cₙ on the calibrated small-angle branch. For rⱼ = 2 cos θⱼ and wⱼ = qⱼ(1−cos θⱼ), D₁, D₂, D₃ sum wⱼ times 1, 2+rⱼ and (1+rⱼ)². With D₁ positive the third check

    D₁ D₃ = (D₂ − D₁)²

is exact precisely when all positive weights have the same r. This is the weighted variance identity in [Lean](Decoder.lean). On the admitted branch 0 < θ < π, use

    r = D₂/D₁ − 2                θ = acos(r/2)
    q = D₁/(1 − r/2)            radiation = q sin θ / h
    Δ = (r φ₁ − φ₂)/(h(2−r)).

The two sine contributions cancel because sin(2θ) = r sin θ. Check the complete complex rates at all three waits. One wait alone admits different angles, occupations and static gaps for the same complex return. This minimum concerns unknown single-frequency displacements on this phase branch. Radiation common to both alternatives is invisible.

## What changes the answer?

| Preparation | Stationary change | Radiated work |
|---|---:|---:|
| A to H | −1/12 | 1/14 |
| A to B | +1/28 | 1/14 |
| A to H, second lower moved from 999 to 968 | +5/84 | 1/14 |
| A to H, extra price 1/20 only on arrival | −1/30 | 1/14 |
| A to H, extra price 11 per unit of material | −1/12 | 1/14 |

For the third row interchange the upper and lower on the two spectator sites and prepare the corresponding gradient afresh. A bare swap can add a pulse. The opening reading from A toward H changes from −11/7 to −5/7 thirds. A transfer adds three thirds. The change in the total field bill is therefore 6 × (6/7) / 36 = **1/7**, exactly the change between the two measured gaps. [The separate no-radiation test](../medium/README.md) measures the reverse H to A gap of +1/12 on the original preparation.

The last two rows are detector controls. Both outcomes contain one lower and one upper. Adding the same cost to a lower wherever it sits, or any cost per conserved load, leaves the return rates unchanged. A cost at H alone changes them. The field explains the observed gap. The measurements leave the energy of a lower above vacancy and the work supplied by the double undetermined.

**Resolution.** Add the face across 996–999. The third loss exceeds the prediction by 0.0000783943 and the decoder refuses a price. For errors ≤ 0.0000005 on each probability the error in each log magnitude or phase is below 0.0000016, since the smallest visibility exceeds 0.943. With D₂/D₁ below 3.24 throughout these intervals, the sum of absolute derivatives of D₃ − (D₂−D₁)²/D₁ is below 16. Its uncertainty is below 0.000026, separating these two tests. These are design bounds for exact settings. No finite sample or experimental precision is claimed.

From RER run the [mounted opening check](../branches/README.md#reproduce) and then

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.light_balance.support.fringe
python3 -B -m "$m.measure" --verify
python3 -B -W error -m pytest -p no:cacheprovider -q --pyargs "$m.test_measure"
cd Lean
lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_02/light_balance/support/fringe/Decoder.lean
~~~
