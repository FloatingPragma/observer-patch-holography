# What a distant observer learns about the moving charge

**A receiver at 0–3 and the idle holder at each contact recover the mean exposure of the active tip.** That reconstruction predicts a second receiver at 33–74. With a weak incident wave, the response varies across frequencies even when the interaction coefficient is fixed. Two drives made of disjoint frequency bands can give identical local inputs and indistinguishable responses over three contacts.

[Records](probe.json) · [Calculation](probe.py) · [Checks](test_probe.py) · [Proposed joint action](../joint_field/ACTION.md) · [Row 23](../row_23/README.md)

## What the observers compare

Use the [four-contact preparation](../joint_field/README.md) with A = 10–11 and B = 10–13 visited alternately, starting on A. The strict repair prepares a coherent pair with a relative minus sign. A sharp control keeps the lower at 10. The erased control replaces the neutral upper by a vacancy while retaining the coherent alternatives. Keep the initial displacement compensated at 36, 39 and 74 and the inherited c5 fluctuations. No one copies a position during flight.

At each matched count 1 through 4 use fresh preparations. Observers 10, 11 and 13 report the terminal frequencies of the lower. Observers 0 and 33 each compare their mean outward electric reading with the freely propagated reference for the same launch, including any incident wave, with the lower held at 10. Call these differences R on 0–3 and S on 33–74. Choose S by the largest absolute first response to B among links disjoint from 0, 3, 10, 11 and 13, breaking ties by seam index. This choice uses only the free field calibration. Keep S out of the reconstruction. All reports use the observers’ matched record counts. One field step and one specified contact per count are supplied.

## Removing propagation from the readings

Use the [signed impulse calibration](../joint_field/LINES.md) with electric and face updates B′ = B − N E and E′ = E + M B′. In these equations B denotes face amplitudes. Write K = M N. On this tree the signed electric reading decomposes as

    E = y + 3 Q P,    Q = [e_A, e_B],    P = (P₁₁, P₁₃)ᵀ,

where the two projectors indicate the lower at the tips. The electric coordinate y is unchanged by the first factor of the [action](../joint_field/ACTION.md). The face kick integrates the electric reading through that factor. Define d(t) as the integral of the means of P over its unit parameter interval at visit t, starting at t = 0. These are contact averages. The internal integration variable supplies no additional clock reading or trajectory.

The face update on means is therefore −N(⟨y⟩ + 3 Q d(t)). The second factor advances y by M times the new face amplitudes. Subtract the free reference, eliminate the faces, and call the remaining mean of y the vector u. Then

    u(−1) = u(0) = 0
    u(t+1) = (2I−K) u(t) − u(t−1) − 3 K Q d(t).

At the remote links the direct term 3 Q P vanishes. Put h(0) = 0, h(1) = −3 K Q and propagate h by the homogeneous recurrence. Thus R(n) and S(n) are the corresponding rows of Σ h(n−t) d(t) over 0 ≤ t < n. The [test](test_probe.py) checks both columns against exact rational signed face launches for all four counts. The first rows are

    h_R(1) = (−2/29, 2/29)
    h_S(1) = (0, −2/5).

The idle tip retains its occupation throughout a visit. Its terminal probability gives that component of d(t). The other component has nonzero coefficient at R on the first available count. Consequently the four active exposures x are determined successively. With z the idle reports, write R = L x + T z and S = U x + V z. The diagonal of L alternates between −2/29 and 2/29. The predicted second reading is

    S = U L⁻¹ R + (V − U L⁻¹ T) z.

| Preparation | Active exposure at counts 1, 2, 3, 4 | Predicted S(4) | Direct S(4) |
|---|---|---:|---:|
| Sharp | .18148, .09093, .60851, .15794 | −.117135 | −.117135 |
| Strict | .50961, .08595, .49052, .32254 | −.146270 | −.146270 |
| Erased | .50961, .08595, .33816, .36933 | −.170357 | −.170357 |

The direct calculation evaluates a separate quadrature on the same finite oscillator evolution. All twelve receiver comparisons agree within 10⁻¹⁰ numerically. Substituting the final tip probabilities for both exposures gives **−.204091** on the strict fourth reading. The instrument distinguishes that substitution.

For componentwise input errors e_R and e_z, the bounds are |L⁻¹| e_R + |L⁻¹ T| e_z for x and |U L⁻¹| e_R + |V − U L⁻¹ T| e_z for S, with absolute values taken entrywise. The [analytic truncation allowances](../joint_field/ACTION.md#error-from-the-occupation-cutoff) of 8.5 × 10⁻⁶ and 2.82 × 10⁻⁶ respectively give maxima below .000443 and .000206. These bound propagation of input error alone. The test checks every corner of that box. The kernel is taken as calibrated. Measurement noise, clock mismatch and floating arithmetic would need separate allowances.

## Predicting a weak response from the same action

Prepare a source-free displacement on a [calibrated field line](../joint_field/LINES.md). Normalize the electric eigenvector to one on A and set the initial face difference to N E / 2. This gives a cosine at the two contacts with zero added divergence. In each group of lines 1–9, 10–17 and 18–26 choose the unit eigenvector with greatest absolute component on A. The apparatus supplies this extended launch. After launch there is no continued drive. On the strict preparation use both signs of amplitude .2 and subtract each sign’s own free reference. Read the three address probabilities and the two remote differences at matched count 3.

The [contact history sum](../joint_field/ACTION.md#two-ways-of-calculating-the-same-readings) gives an independent derivative at zero displacement. Denote by C_ab the conjugate amplitude of history a times the amplitude of b and their field overlap. Pair only histories ending together with the same spectator parity, including the parity weight. Let x_a list the two tip fractions in each of the three visits. A change bᵣ of the incident mean at one tip and visit multiplies each pair by exp(i F (x_aᵣ − x_bᵣ) bᵣ), where F = 6χ = 1/18. For each terminal address sum C_ab over its pairs. For the dwell at coordinate j sum Re(C_ab x_bⱼ) over all terminal addresses. The latter follows by differentiating only the ket evolution with respect to the corresponding diagonal price. Inserting the projector in that exponential and summing the final outcomes cancels the subsequent unitary evolution.

Differentiate the pair factor to get both response matrices. Contract with the six incident means and propagate the dwell derivative to both receivers. A later visit has zero influence on earlier exposures. Six and seven integration nodes agree to 10⁻¹⁰ on these matrices. The table gives the derivative followed by the two-sign secant per unit input on A. Frequencies are radians per matched count.

| Line | Frequency | Initial B/A | Return at 10 | Difference at 33–74 |
|---:|---:|---:|---:|---:|
| 3 | .463320 | −.818146 | −.01949194 / −.01948999 | .00617235 / .00617227 |
| 13 | .860886 | −.334263 | −.01092676 / −.01092607 | .00620581 / .00620574 |
| 24 | .991133 | +.558764 | −.00838149 / −.00838107 | .00623990 / .00623983 |

The oscillator calculation uses total occupation at most eight for the driven tests. The maximum numerical difference on all fifteen comparisons is below 2.10 × 10⁻⁶. This checks consistency at finite amplitude. It is no certified precision for the derivative. The first two pilots were inspected during development. No response coefficient was fitted.

## A control with disjoint frequency bands

The [band test](test_probe.py) forms the six local inputs from cosine modes 1–13 on one launch and 14–26 on another. Solve for the least total squared electric coefficients with those inputs equal and initial A equal to one. The seven constraints have numerical rank seven. The two solutions give the same three pairs to 10⁻¹³ before multiplication by .2.

    (1, −.406625), (.621275, −.248711), (−.229391, .100880)

The joint generator in the displaced frame sees only these values and the unchanged fluctuation operators. Hence identical inputs imply identical address probabilities and free-subtracted remote differences for that window, even with feedback. The numerical evolution checks all three preparations. At the next visit the unscaled B inputs are .361505 and .368694. The incident fields themselves can be distinguished, including away from the contact region.

These comparisons recover a finite source response and a way to remove free propagation. The [proposed split](../joint_field/ACTION.md) remains an extra assumption beyond registered v4. A frequency-dependent return here is compatible with a fixed price, different spatial profiles and different contact histories. Row 23 still needs an independently calibrated change in the interaction after those effects are accounted for and an onset tied to the lightest charged excitation. No energy conservation or physical time calibration follows from this test.

## Replay

Simulated follow-ups on the enrolled Level 1 chart, release `20261203-electric-seams-v1`, seed 2026120113, mounted manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The archive supplies geometry. From the repository root omit `--mounted` for the deposited chart.

    .venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.openwave.local_energy.probe --mounted
    .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/local_energy/test_probe.py
