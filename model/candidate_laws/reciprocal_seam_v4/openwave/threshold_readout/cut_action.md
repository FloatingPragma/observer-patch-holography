# A Lagrangian for the electric readings of four pairs of holders

**The source fixes a quadratic action for a specific measurement.** Apply any finite train of weak phase pulses on one array of cuts. The action predicts the change in the mean electric reading on every cut in that array to first order. A separate simulation checks the prediction after three pulses, out to twelve sweeps. The derivation also shows why a short fit with positive kinetic coefficients can fail.

[Prediction and held readings](cut_action.json) · [Calculation](cut_action.py) · [Tests](test_cut_action.py) · [Direct field comparison](nine_scale.md) · [Positive kinetic test](positive_action.md)

## What is supplied

Use the [two held preparations](../row_15/nine_meter.md) on holders 1557806147 through 1557806862, with zero exterior and parked faces. The path and priorities come from Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. This is a simulated follow-up. The registered sweep U is the ordered product of the [specified electric and exchange turns](../../SPEC.md#the-local-comparison) on the free eight links including the ninth electric wait. Choose one lowest stationary duration line. The held companion, line preparation, clocks, phase actuators and oriented flux calibration are supplied.

Take either the four even cuts or the four odd cuts. Use the [individual appointments](nine_scale.md#forecast-a-separate-experiment) sᵢ for that array. A pulse of amplitude Jₙⱼ applies exp(iJₙⱼFⱼ) after sⱼ + 4n continuing counts. Fⱼ is the cut in thirds. Read the mean at i after sᵢ + 4k counts on copies stopped only once. Subtract the undriven mean. No global time or continuous duration is assumed.

## From the local rule to an action

Write U|m⟩ = exp(−iqₘ)|m⟩. Label the chosen launch by 0. Move each cut back through its own first sᵢ visits to define the input operator Bᵢ = U(sᵢ)† Fᵢ U(sᵢ). The launch ket and columns here calculate probabilities of observer comparisons. Define

    δₘ = qₘ − q₀,        Cᵢₘ = ⟨0| Bᵢ |m⟩.

For ℓ = k−n > 0 the response to a single pulse is

    Rℓ,ᵢⱼ = −2 Im Σₘ exp(−iℓδₘ) Cᵢₘ conjugate(Cⱼₘ).

This follows by differentiating the pulse and expanding the ordered two-point comparison. The [reciprocity theorem](reciprocal_clock.md) makes the result symmetric in i and j at these aligned appointments. Averaging the two orders cancels the imaginary antisymmetric part of each coefficient. Even where the native count order overlaps, |sᵢ−sⱼ| ≤ |i−j| and the pulse needs at least |i−j|+1 visits to affect the other cut. Such terms vanish. Responses at ℓ ≤ 0 are zero. Therefore

    Rℓ = Σₘ 2 sin(ℓδₘ) Re(Cₘ Cₘ†),      ℓ ≥ 1.

Use two real coordinates xₘ per column. Write Hₘ = √(2|sin δₘ|) [Re Cₘ, Im Cₘ] and σₘ = sign(sin δₘ). Drop terms with zero sine. One discrete Lagrangian is the sum over m of

    Lₙₘ = σₘ (cos δₘ ‖xₙₘ‖² − xₙₘ · xₙ₊₁,ₘ) + Jₙᵀ Hₘ xₙₘ.

Stationary variation gives xₙ₊₁,ₘ = 2 cos δₘ xₙₘ − xₙ₋₁,ₘ + σₘ Hₘᵀ Jₙ. Start with zero deviation and zero incoming deviation. Read Σₘ Hₘ xₖₘ. The sine recurrence proves the formula for every impulse. Superposition then proves the linear response to any finite train. No coefficient comes from fitting the driven records. Auxiliary modes provide one realization. The derivation requires neither minimality nor a unique choice of coordinates.

## Test a new pulse train

Use source vectors (1,2,−1,0)/2, (0,−1,−1,1)/2 and (−1,0,1,1)/2 at n = 0, 1 and 3. The recurrence uses the source turns and the launch. A separate native propagation applies the entire train multiplied by +10⁻⁵ or −10⁻⁵. Divide the difference of the reported means by 2 × 10⁻⁵. Each sign is a new preparation. The receipt stores predicted derivatives in billionths and raw electric means in trillionths.

| At k = 12 | First cut | Second | Third | Fourth |
|---|---:|---:|---:|---:|
| N even | −.851180 | −2.243658 | 1.459834 | 1.422136 |
| N odd | −1.405106 | −.310155 | 1.429039 | .363832 |
| P even | .716485 | .634263 | .213076 | .355557 |
| P odd | 1.582993 | .545602 | .534662 | .174574 |

All four profiles agree within 10⁻⁷ at k = 0, 1, 2, 3, 4, 7 and 12 in numerical replay. This precision is computational. For a measured mean tolerance η the central difference adds at most 10⁵η. The total absolute source weight is 5, the cut widths at most 9. The same [commutator estimate](nine_scale.md) gives truncation error below 4.5 × 45³ × 10⁻¹⁰/6 < .000007. These checks are separate from the finite algebraic implication above.

## Why a negative coefficient does not decide the law

For a real discrete quadratic action with positive symmetric temporal coupling, reciprocal source and readout, and no further time terms, the responses must satisfy [positive moment inequalities](positive_action.md). The measured entries violate them. A trial with just the four measured coordinates predicts R₃ = R₂ R₁⁻¹ R₂ − R₁. The norm of the error exceeds one on all four panels.

There is also a positive **continuous** oscillator interpolation. Choose Ωₘ = δₘ modulo 2π in (0,2π), with zero-response terms omitted. Couple the source and readout through √(2Ωₘ) [Re Cₘ, Im Cₘ] on a unit-mass oscillator of frequency Ωₘ. A unit impulse gives the factor sin(ℓΩₘ)/Ωₘ, reproducing the same integer readings. Frequencies above π allow negative sampled contributions. This control introduces an interpolation with no independent physical time calibration. A different interpolation can assign different between-count energies.

**[One pair suffices to test the kinetic assumption](one_cut.md).** On the same cut a stable positive discrete fit first fails at sweep 13 on P and 23 on N. The [within-sweep comparison](reciprocal_clock.md) checks what happens if one extends a fitted oscillator to equally timed individual counts without any switching.

The result is a source-derived linear electric response on a held guide. It does not supply either body's rest energy, an independently normalized running coupling, a continuum quantum field theory or a gravitational action. The [three-register entropy test](../consensus/volume_test.md) examines a different premise needed for the volume description.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_cut_action" "$p.test_nine_scale" "$p.test_reciprocal_clock" "$p.test_positive_action"
~~~
