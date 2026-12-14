# How much transverse energy could the cutoff miss?

[Level 3 inputs](sphere_input.py) · [Release and field reading](sphere_field.py) · [Scalar and chart checks](test_sphere_error.py) · [Joint proposal](ACTION.md)

**Below 4 × 10⁻⁸ per reading** through count four for every arm, in the complete transverse energy above vacuum. This bounds the effect of limiting total oscillator occupation to 12. For differences of two readings add their allowances. The argument assumes the stated joint proposal, geometry, initial vacuum in translated coordinates and exact arithmetic. Floating-point propagation, detector errors and the physical choice of this energy require separate checks.

## Which reading?

Use the second moments of all 394 nonuniform mode pairs, including their means. In coordinates with unit action, [xᵢ,p̄ⱼ] = iδᵢⱼ. Let T be the lower-at-87 projector. For C the seam-by-face incidence and A the diagonal areas, take positive eigenvalues kᵢ and orthonormal axes V of A⁻¹ᐟ² Cᵀ C A⁻¹ᐟ². Write b for row 123 of C A⁻¹ᐟ² V. The raw link convention κ = 18 enters when translating the +3 write into these unit-action coordinates. With h = 1/3,

    νᵢ² = kᵢ(1 − h² kᵢ/4),       dᵢ = 3 bᵢ / (√18 kᵢ)
    H_eff = ½ Σᵢ [(p̄ᵢ − h kᵢ dᵢ T/2)² + νᵢ²(xᵢ + dᵢ T)²]
    excess = ⟨H_eff⟩ − ½ Σᵢ νᵢ.

Here x,p̄ are freely rotated quadratures in the interaction picture. The electric write leaves raw magnetic flux fixed, hence the shift in centred flux. The energy is in the units of `field_energy`, with no additional factor h. The comparison includes all transverse modes, excluding the static longitudinal price. This bound makes no claim of conservation under the joint contact.

## Bounds from the chart

Set L = Σ bᵢ²/kᵢ ≤ 1, a diagonal of the orthogonal projector onto the range of C A⁻¹ᐟ² by singular value decomposition. Each nonzero incidence row is a signed difference. Squaring and using (u−v)² ≤ 2(u²+v²) gives max kᵢ ≤ 2 max_f degree(f)/area(f) = 12. Both active faces have area one, so Σ bᵢ² = 2. The creation vector f for the incident electric reading therefore satisfies

    ‖f‖² = 9 Σ bᵢ²/νᵢ ≤ 9 √(3/2) √(2L) ≤ 9 √3.

Each interaction lasts one unit with coupling r = 6χ ‖f‖ = ‖f‖/18, unchanged by the free rotations. Thus cumulative coupling R ≤ 4r < .878.

Let N count total quanta and X = a + a† be an auxiliary *single* ladder used only to bound norms between number sectors. In the excess operator the free term is Σ νᵢ Nᵢ ≤ 3N. The write contributes cT with c = Σ kᵢ dᵢ²/2 = L/4. The linear term times T has creation coefficients of squared norm Σ νᵢ kᵢ dᵢ²/2 ≤ 3c, obtained by expanding the two squares. Thus block norms of the excess operator are bounded entry by entry by

    B = 3N + ℓ X + 1/4,       ℓ = √(3/4).

The four incident directions span the only excited modes in the translated picture. Complementary modes remain in vacuum. For the projected evolution the final second moments still use the full raising operator, including occupation 13 for measurements.

## Why an unbounded energy admits a small error

After removing terms preserving N, the remaining generator couples n to n+1 with block norm at most r√(n+1). Taking absolute bounds on the ordered expansion gives the nonnegative matrix exp(RX), for both exact and projected propagation. Its vacuum column is

    hₙ(R) = exp(R²/2) Rⁿ / √(n!).

This identity follows by differentiating the column, or by normal ordering. Every finite starting sector has a convergent ladder series by the same ordering. For cutoff M = 12 put m = M+1. Duhamel's formula applied to the projected solution leaves just its missing transition from M into m. Thus the norm error in sector n is at most

    ∫₀ᴿ √m h_M(s) [exp((R−s)X)]ₙₘ ds.

For the expectation difference put that error on one side of the quadratic form, with either solution on the other bounded by h(R). Sum both terms. With y = 2R−s, the factor multiplying √m h_M(s) in each term is bounded by

    ⟨0| exp(RX) B exp((R−s)X) |m⟩
      = (3R+ℓ) √m h_M(y) + [3R(R−s)+ℓ y+1/4] h_m(y).

Indeed ⟨0|exp(RX) N = R ⟨0|exp(RX) a and commuting a through the next exponential adds R−s. The X term differentiates h_m(y). All sums of majorants converge by the displayed formula. Use sy ≤ R² and (s²+y²)/2 ≤ 2R², then integrate over an interval of length R. The error is bounded by

    2 exp(2R²) R^(2M+1) / M! × [(3R+ℓ)(M+1) + 2R(3R²+2ℓ R+1/4)].

The [test](test_sphere_error.py) checks the geometry and rounds the last formula upward with rationals at .878. Mixtures inherit the bound by linearity. Separately, the numerical mode norm gives R ≈ .621652. Conditional on R ≤ .622, the same bound is below 2.45 × 10⁻¹². Only the first allowance is independent of numerical diagonalization.
