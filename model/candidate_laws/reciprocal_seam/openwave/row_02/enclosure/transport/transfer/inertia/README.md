# Does extra field energy make the charge harder to move?

**Yes on a closed ring. The increase fails a quantitative test of rest energy.** The first added gap predicts a response of 0.941351 at the next line. The separate signed current calculation gives 0.940865. Even if each reading is uncertain by 0.00001, the discrepancy exceeds 0.00044. Halving the exchange rate leaves a discrepancy above 0.00020. No fixed nonnegative weighting of the three measured energy terms removes the failure.

[Design and prior knowledge](DESIGN.md) · [Signed probabilities](readings.json) · [Calculation](measure.py) · [Finite inference](Inertia.lean) · [Error check](BOUND.md) · [Tests](test_inertia.py)

## A work calibration that could have succeeded

If an attached excitation contributes its energy to the inertia of the moving body, measuring that increase would give a reference without removing the charge. Let d₁ and d₂ be two work gaps above a stationary line. Let C₀, C₁ and C₂ be slopes of the signed current of that charge under a small calibrated phase per hop. Suppose the same excitation carries the added work, the impulse and velocity conversions are common, and the inverse slope is proportional to the total rest energy R+d on these preparations. Then

    1/Cᵢ = k (R + dᵢ),     d₀ = 0
    R = d₁ C₁/(C₀−C₁)
    C₂ = d₁ C₀ C₁ / (d₁ C₁ + d₂ (C₀−C₁)).

The [internal energy and inertia theorem](../../../../../../../../../Lean/Geometry/InternalEnergyInertia.lean) derives the required addition law for a particular composite action. It also exhibits another action with the same stationary prices and different inertia. The [mass comparison](../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean#L56) requires the same gain on the two preparations. We test a necessary consequence without assuming its physical premises have been met.

## The original contact and the prepared copies

Use [Level 202 lead 79044661257994](../../../../catalogue_balance/README.md), release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Add 1553752000 to each short address. The archive identifies the 664–688 opening, its sharp outcome with the lower at 664 and the [enrolled surroundings](../escape/README.md). The calculations below use fresh replicas. A threefold rotation symmetry of this apparatus is supplied by its preparation.

Close the hexagon 664, 996, 1016, 968, 644, 688 in that order, with one leaf at each seat. Use positive colours at leaves 667, 1019 and 647 and neutral upper singles at 999, 971 and 691. Put a double at 664, a vacancy at 688 and neutral uppers on the rest of the rim. Start with a balanced stationary gradient and the c5 oscillator vacuum. Only the double and vacancy can split. Keep both collar coins. Separate matched sharp trials by whether the lower stays at 664 or moves to 688. Each has probability ½. The other five rim seats now all hold uppers. Further ordinary comparisons are quiet. Substituting vacant seats for uppers in a separate follow-up gives the same signed writes, as on the [024 reference](../README.md) at 1553777120.

On this cut the stationary costs at even and odd seats are 7/36 and 17/72 of a field unit. The first is subtracted throughout. Each forward exchange writes +3 in electric thirds and adds ½ on each of the six directed rim links after subtracting the new stationary gradient. The opening move is a backward step. Supply the [simultaneous release and phase control](../../../../dressed_charge/CIRCUIT.md) and the [field clock](../../../../../../SPEC.md#declared-construction) with one step h = 1/3 per continuing local record. The oscillator turn is θ = arccos(2/3), its rotation generator ν = 3θ, and its quadratic work per quantum Ω = √5. These two frequencies are distinct. Each hop displaces the oscillator by α = 1/√(24Ω).

## A separate probe for the current

Restrict to the sector unchanged by a translation of two seats, retaining the two sublattices. With U the swap of sublattices times the oscillator displacement D(α), N the oscillator number and J the supplied exchange gain, the generator is

    H(q) = νN + diag(0,1/24) + J − J (exp(iq)U + exp(−iq)U†)/2.

The operator is a follow-up instrument. The ordinary journal does not switch it on. For each oscillator band n = 0, 1, 2 take the lower line of this sector. Keep every other preparation in the denominator. At q = 0 the squared overlap of the localized input with a line is one third of the squared overlap with its occupied sublattice component. The factor 1/3 comes from the three equivalent seats. Use the vacuum for stay, D(−α) on the vacuum for move. The resulting probabilities below are conditional on the opening outcome and include the translation selection.

| Line at J = 1 | From stay | From move | Energy relative to the common subtraction | Current slope |
|---|---:|---:|---:|---:|
| 0 | 0.17016946 | 0.16016049 | 0.02985447 | 0.97628647 |
| 1 | 0 | 0.00298316 | 2.57145161 | 0.95849982 |
| 2 | 0.00000105 | 0.00001769 | 5.11287909 | 0.94086459 |

Oscillator parity makes the first excited line inaccessible from the observed stay input. The rarer second excited line has a combined acceptance of about nine per million before the sign probe. These are calculated rates. No such spectral selection was run in the archive.

On separate prepared copies resolve the same lines at opposite phase settings. Compare the displaced one-seat shift with idle using a quarter-turn reference. Count the plus outcome with probability p = (1 + Im⟨exp(iq)U⟩)/2. Differentiating the line gives J(2p−1), the sum of its signed link currents. The [six-seat calculation](angle.py) uses q = ±0.002, ±0.004, ±0.006. It gives the same zero-phase slopes as the independent response equation to within 0.0000001. The current is a circuit reading. Neither a mechanical impulse nor a proper length is supplied by the phase setting.

## Which part of the work changed?

At J = 1 the first two energy gaps are 2.54159714 and 5.08302462. Inferring R separately gives 136.96338 and 135.01367 in generator units. At half gain the two inferences are 134.69198 and 132.77455. These inconsistent numbers give no rest energy for an anchor. Keeping the opening but turning off the oscillator displacement **during hopping** makes all three slopes equal. It preserves the gaps due to the oscillator itself. A synthetic positive control with R = 7, gaps 1 and 3 and slopes 2/(7+d) recovers 7 and predicts the last slope exactly.

The increase of inverse response is larger on the second step. Each measured energy term has a smaller increase on that step. Here the second difference of a reading f means f₂−2f₁+f₀.

| Gain | Inverse response | Exchange | Stationary electric | Oscillator |
|---|---:|---:|---:|---:|
| 1 | +0.000547681 | −0.000167009 | −0.000000211 | −0.000002443 |
| ½ | +0.001103883 | −0.000084530 | −0.000000464 | −0.000000624 |

The [sign test](Inertia.lean) consequently rejects every positive common conversion with arbitrary constant offset and fixed nonnegative weights on these terms, including replacing ν by Ω in the work reading while retaining the same measured lines. This result does not cover changing the generator, adding other stress or support terms, or a different moving excitation. A field confined to the apparatus may resist the current without travelling with the lower.

## A local check on the boundary

On separate copies return to the original opening and keep the exchange drive off. Compare the move and stay readings of 664 towards 688, immediately and after each free step. Both preparations have the same incoming field. Their initial difference is +3 on this seam, with no magnetic difference. The [surrounding contacts](../escape/README.md) matter.

| Active faces | 0 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|
| Isolated ring | 3 | 8/3 | 20/9 | 53/27 |
| Three central faces | 3 | 7/3 | 41/27 | 289/243 |
| Enrolled surroundings | 3 | 7/3 | 41/27 | 7/6 |

For oriented face columns C, area matrix A and unit seam vector e, set L = CA⁻¹Cᵀ. The electric difference starts with E₋₁ = E₀ = 3e and obeys Eₜ₊₁ = 2Eₜ−Eₜ₋₁−LEₜ/9. Thus the four readings determine μⱼ = eᵀLʲe for j = 1, 2, 3. The enrolled case gives 2, 14 and 207/2. These moments need only Le and (Le)ᵀL(Le). All faces touching the support of Le are known with their joined areas. If there were one nonzero frequency and a stationary term, the positive spectral weights would obey μ₁μ₃−μ₂² = 0. Instead the determinant is 11. This excludes a single rotating line plus an offset for this opening at this contact. The closed ring calculation has no automatic transfer to the whole slice.

From RER with the mounted archive and adjacent Collider run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport.transfer.inertia
d=model/candidate_laws/reciprocal_seam/openwave/row_02/enclosure/transport/transfer/inertia
python3 -B -W error -m "$m.measure" ../large-defect-collider
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Inertia.lean")
~~~
