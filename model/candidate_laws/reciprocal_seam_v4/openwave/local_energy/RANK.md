# Can a distant observer tell that motion continued?

[Two-count test](rank.json) · [Five-count control](late.json) · [Pulse calculation](rank.py) · [Magnetic comparison](late.py) · [Independent checks](test_rank.py)

**Two counts distinguish a fixed binary source from the proposed joint electric pulse. They can also be fooled by one magnetic preparation.** A later observation separates these two examples. All measurements use 10–11 repeatedly, with the other contacts held. Each terminal count uses a fresh copy. All differences use the same held-10 field as reference.

## The first two records

At 0–3 read the electric mean. Keep the initial translated field fixed. Subtract the sharp 11 launch from the sharp 10 launch for the first column. Subtract the −i launch from the +i launch for the second. On the [joint electric exponential](../joint_field/ACTION.md) the two rows are

| Count | Sharp contrast | Phase contrast |
|---:|---:|---:|
| 1 | .04393404 | −.04381628 |
| 2 | .01712964 | −.10359899 |

If the remote response depends on just one initial binary projection, both columns are proportional to the same difference of two response histories. The determinant must vanish. Here the determinant is −.00380097. The [midpoint pulse](CONTACT.md) gives −.00234916. The held and conjugated controls both give zero. For independent errors ≤ ε per signed mean, the determinant error is at most 2ε times the sum of the four absolute contrast entries plus 8ε². At ε = .0001 the two nonzero determinants are separated from zero by a factor above 70 in each case. This is a hypothetical resolution, with no claim of that many physical samples.

### A restriction on the action

This test applies to an entire class of proposed repairs. Work on one charged two-word contact with the same electric translation and fixed central readings as before. In translated coordinates let the update be U = F R(q), where F is the spin-independent free step on y and Φ. Here “spin” means the two-dimensional **address** factor only. The unitary two-by-two multiplier R may depend smoothly on every transverse electric coordinate q. This includes the proposed single electric exponential and separate electric pulses with the magnetic shear last. Assume smoothness and growth bounds sufficient to act on Schwartz vectors. The field wave and the address input are prepared independently in these coordinates. Remote readings are field-only observables without conditioning on any address result.

Take the normalized [transverse axes](../joint_field/AREA.md) with singular values rᵢ = √λᵢ. Write qᵢ for the transverse components of y and pᵢ = Zᵢ−rᵢqᵢ/2. The commutator is [qᵢ,pⱼ] = i rᵢ δᵢⱼ/(2χ). Set cᵢ = 1−λᵢ/2 and mᵢ = 1−λᵢ/4. Then

    Q(y,Φ) = Σ (mᵢ qᵢ²+pᵢ²) + constant
    F† (qᵢ,pᵢ) F = (cᵢ qᵢ + rᵢ pᵢ, −rᵢ mᵢ qᵢ + cᵢ pᵢ).

Suppose a single conserved reading, on every input and every visit, has the form

    H = χ Q(y,Φ) + Σ (uᵢ qᵢ + wᵢ pᵢ) + h₀.

All uᵢ, wᵢ and h₀ are arbitrary constant Hermitian matrices on the two words. This includes substituting the physical E for y in Q. It allows an arbitrary term **linear in either quadrature** with a different matrix on each mode.

1. Conservation gives F† H F = R H R†. The free side replaces uᵢ by u′ᵢ = cᵢ uᵢ − rᵢ mᵢ wᵢ and wᵢ by w′ᵢ = rᵢ uᵢ + cᵢ wᵢ. Compare the coefficients of pᵢ. One obtains w′ᵢ = R wᵢ R† + i rᵢ (∂ᵢR) R†. Along each coordinate this is a constant-coefficient equation with solution R(q+t eᵢ) = exp(−it w′ᵢ/rᵢ) R(q) exp(it wᵢ/rᵢ). Thus R is a finite sum of exponentials of real linear phases, by traversing the axes in a fixed order.
2. Complete the squares in pᵢ. The preceding equations transform the entire squares, including derivative terms. The remainder consists of the linear q terms and a constant matrix h₀−Σ wᵢ²/(4χ) on the right, conjugated by R, with the corresponding primed terms on the left. Independence of distinct exponential frequencies times linear polynomials forces u′ᵢ = R uᵢ R† separately at every q. For example, Fourier transform in q and compare first derivatives of point masses separately from the point masses.
3. If R(q) differs from its value at zero only by a scalar phase, the evolution factors and the remote contrasts vanish. Otherwise two nonparallel traceless uᵢ are impossible, since their common unitary commutant is scalar. If every uᵢ were scalar, so would every wᵢ be by the formula for u′ᵢ and rᵢ mᵢ ≠ 0. The differential equation would again give scalar phase dependence.
4. The remaining case has a single nonzero traceless axis N, mapped to N′ by R. The q-dependent part R(q)R(0)† is diagonal in the N′ basis, with a nonconstant relative phase. Its logarithmic derivatives are diagonal there. The off-diagonals of R wᵢ R† in that basis therefore must be constant by the p equations. A nonconstant phase multiplying a constant can be constant only if the off-diagonal vanishes. All wᵢ commute with N. Hence every u′ᵢ also commutes with N, so N′ = ±N (using equal normalization). All R(q) are diagonal in the same basis or all interchange the two axes.
5. Repeated propagation now follows two deterministic word sequences in that basis. Tracing the word at the remote measurement eliminates their interference. Each history is weighted by one initial projection. The remote contrast matrix has rank at most one.

Thus the measured nonzero determinant excludes every such conserved energy for a pure electric multiplier with these hypotheses. The [separate proof](JOINT.md) treats higher flux orders on the specific joint rule. This argument imposes no requirement that a successful candidate match the determinant of an experimental extension. It identifies a consequence observers could actually compare.

## A positive energy control that evades the two-count test

Consider a different, supplied local rotation using the *next free* value of the active electric reading. Use the central translated field y of the first word. Put l = h C A⁻¹ Φ and

    x⁺ = [(I−K)y + l]ₐ + (J/2)(1−Kₐₐ)
    Y = i[P,S]  in the two-word basis
    D = exp(−i χJ x⁺ Y)
    U = D† F_E D,    H = D† χ Q(E,Φ) D.

Here P = diag(0,1), S is the swap X, and F_E propagates the physical E with the word held. The matrix i[P,S] has upper-right entry −i. The centered reading x⁺ averages the two free predictions **from the present input**. It does not require future data. It uses a magnetic quadrature and hence lies outside the electric-multiplier class. Its coefficient is the old half relative electric phase per unit field. No independent principle selects this rotation. The ordered action uses that rotation, the old free factors, and the inverse. At fixed contact the measured H is exactly conserved. This follows by conjugation, and D on a terminal copy followed by three electric acquisitions reads it. Realizing D as a booked detector is an extra assumption.

Use 6–20, [selected earlier](../joint_field/RANGE.md), outside the first electric response of 10–11. This reader commutes with D since Kᵣₐ = 0. Its one-count contrast vanishes because the free electric components at the same count commute. No corresponding short-range claim is made for arbitrary matter or flux readers. At counts two and three the phase and sharp contrasts already have **nonzero determinant −.00195707**, although Uⁿ = D† F_Eⁿ D and this receiver sees only propagation from one initial rotation. The joint electric pulse gives −.00157857 at these same stops. Both exceed the determinant error for .0001 per mean by a factor over 30.

## What counts four and five distinguish

Let hₙ be the [free impulse response](PROBE.md) at 6–20 to the active tip, including J = 3. Then h₁ = 0 and h₂ = −2/45. Invert the triangular system on the next four readings,

    Rₙ = Σₜ₌₀…ₙ₋₂ hₙ₋ₜ dₜ,   n = 2,…,5.

For the joint electric exponential the dₜ are the successive mean occupations **during** the first four contacts. The inverse uses only a free calibration and the four remote means. On a different law they are effective inferred source strengths, with no general requirement that they be probabilities.

For the magnetic control the same inversion gives dₜ = ⟨D†PD⟩ + δₜ₁ ⟨Y⟩/2. Indeed D shifts y by +(J/2)K eₐ Y and l by −(J/2)K(I−K)eₐ Y. The extra initial electric and magnetic terms give zero electric difference on the next step and thereafter contribute hₙ₋₁⟨Y⟩/2. The rotated occupation supplies the static term at every step. The [independent test](test_rank.py) integrates the initial rotation against the Gaussian and directly propagates both field differences. Thus d₃−d₀ is zero on this preparation-only control. No second estimate of the launch angle is needed.

| Last minus first inferred exposure | Strict pair | +i | −i |
|---|---:|---:|---:|
| Joint electric exponential | −.044589 | −.624880 | .623878 |
| Magnetic preparation and free propagation | 0 | 0 | 0 |

The absolute row sum of this contrast on raw remote means is 249.507. Mean errors of .0001 cost at most .024951 with the calibration fixed. The two phase settings provide the clearest rejection. The strict pulse is closer to the resolution boundary. This excludes the specified control. A more general prepared field with freely chosen mode amplitudes could mimic a finite trace. Measurements at further independent receivers and controls on what can be prepared remain important.

[Two-count calculation](rank.py) uses an occupation cutoff and an independent path quadrature from the response bank. The [later calculation](late.py) keeps the five sampled oscillator directions, with total occupation cap 11. The [analytic cutoff estimate](../joint_field/ACTION.md#error-from-the-occupation-cutoff) is below .00000273 per mean. Cap eight agrees within 10⁻¹⁰. The [separate comparison](test_rank.py) recovers the same early exposures at 0–3 and 6–20. Floating-point checks and hypothetical measurement errors have different meanings.
