# Can a single generator keep the same short range?

[Energy test](ENERGY.md) · [Reproducible bounds](range_check.py) · [Selected receiver and powers](range_check.json)

**The simplest simultaneous flow tested here conserves its energy at fixed contact. It also changes what observers can detect at a distance within one comparison.** In particular, the two holders 6 and 20 can distinguish two coherent phases at 10–11 one count earlier than the split operation permits. This is an explicit prediction for the extension, with no change to the registered rule.

## Keep the exact free operation

On each nonzero normalized [electric and flux pair](AREA.md) the parent step is

    Y′ = (1−λ)Y + √λ Z
    Z′ = Z − √λ Y.

Define θ = arccos(1−λ/2) and W(λ) = θ/sin θ, with W(0)=1. Use the principal rotation angle on each such plane. With the central flux zero, let

    H₀ = χ (‖E_longitudinal‖² + Σ_λ W(λ) Q_λ)
    H  = H₀ + g (I−S).

Exponentiating the linear Hamilton equations for H₀ gives the old free map. Indeed their matrix on that plane is W times the free map minus its scalar cosine part, i.e. W(M−cos θ I), whose square is −θ² I. This fixes the free Heisenberg operation. The continuation of the central price is a choice. The [code](range_check.py) checks every plane. At fixed contact H is conserved by its own exponential. The positive quadratic field Hamiltonian plus bounded exchange defines a unitary evolution. The active bridge case still uses the registered electric and exchange terms. Equal-charge motion and the booked port menu are unaffected. Switching to a different generator at a later contact could still cost work.

## A phase test with disjoint receivers

Use the [balanced incident field](ACTION.md) and only the first 10–11 contact. In order (lower at 10, lower at 11), use (1,±i)/√2 with the same associated electric translations and neutral upper. This requires a coherent phase setting on otherwise identical launches. The initial charge and electric distributions agree. Let a be the driven seam and r the first seam in source order maximizing |(K²)ᵣₐ| among the 84 seams disjoint from 10,11,13 with Kᵣₐ = 0. This gives 6–20.

Under the split operation, the outgoing remote electric operator equals the free result in the translated coordinates plus J δᵣₐ P₁ − J Kᵣₐ D, with P₁ and D as in the [energy calculation](ENERGY.md). Both coefficients vanish. The entire single-seam distribution agrees for the two phases.

For the simultaneous flow let P project onto the lower at 11. The full exchange commutes with Φ and contributes J eₐ dP/dt to the electric equation. Propagating this source to terminal time 1 gives the change of mean relative to free propagation of the same initial mean,

    δEᵣ = J ∫₀¹ Fᵣₐ(1−t) ⟨dP/dt⟩ dt,
    F(s) = cos((s+1/2)θ) / cos(θ/2).

The formula for F is the electric-to-electric block of the fractional rotation as a matrix function of K. Its value on the kernel is one. No sub-tick report is needed.

### How large is the propagation term?

For 0 < s < 1 expand F = I − Σⱼ≥₁ cⱼ Kʲ. Substituting λ = 2−2 cos θ into the cosine expression gives λ(4−λ) F″ + (2−2λ) F′ + s(s+1) F = 0, where primes differentiate in λ. Matching powers gives

    c₁ = s(s+1)/2
    c₂ = s(1+s)(1−s)(2+s)/24
    cⱼ₊₁/cⱼ = (j−s)(j+1+s) / [4(j+1/2)(j+1)] < 1/4.

On the selected pair (K²)ᵣₐ = −2/135. All entries through power 12 after the first are negative. Use the [exact fractions](range_check.json), 0 ≤ K ≤ I and the geometric tail after power 12. The result is

    .014 c₂(s) < Fᵣₐ(s) < .022 c₂(s).

### Can the source cancel it?

Use centred coordinates z = E − J eₐ(P−1/2). Compare with independent free field and two-word exchange from the very same centred preparation. Expanding the square around z leaves a common constant and the interaction

    2χJ (P−1/2) [ W(K) (z − (h/2) C A⁻¹ Φ) ]ₐ.

The mean free quadratic on the classical displacement is 11+9/4 = 53/4. Completing its square bounds the norm squared of the shifted mean vector above by that value at every time. The centred c5 covariance on this combination is bounded by 32 times identity. On each axis its variance is (1−λ/4) times the unshifted electric variance, by stationarity. The central electric fluctuations vanish. Since W ≤ 5/4 for 0 ≤ λ ≤ 1, the norm of this perturbation on the decoupled unit vector is at most χJ (5/4)√(53/4+32) < 1/4.

Duhamel's formula bounds the vector difference at t by t/4. The derivative of P is g times the second Pauli matrix in the translated address basis, of norm g. Under the independent evolution its mean is ±g cos(2gt). Hence

    ±⟨dP/dt⟩ ≥ g (cos(πt/2) − t/2) ≥ g (1−t − t/2).

Use the lower kernel estimate on the positive term and the upper estimate on the subtraction. Integrating (1−t)c₂(1−t) and t c₂(1−t) gives 7/480 and 17/1440 respectively. With J = 3 and g > 3/4, each signed shift exceeds .0001671875 in electric units. The [two means differ by more than .000334375](Records.lean). The proof uses analytic inequalities and rational chart powers. The numerical fractional rotations provide a cross-check.

This is a prediction for a mean, with statistical resolution still to establish in an instrument. It tests the one-comparison spatial support of this chart operation. It establishes neither superluminal propagation in reconstructed spacetime nor an obstruction to every possible local energy-conserving operation. If unchanged first-count support is required, this simultaneous interpolation fails that additional test.
