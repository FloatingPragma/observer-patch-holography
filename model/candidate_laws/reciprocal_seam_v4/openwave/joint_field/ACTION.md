# A joint action for one release interval

[Measurements](README.md) · [Registered exchange](../../SPEC.md#the-local-comparison) · [Inherited c2–c6 conventions](../../../reciprocal_seam/SPEC.md#electric-seams) · [Earlier separate actions](../../research/observer_clock/ACTION.md)

The [fixed-contact alternative](fixed.md) changes the coupling in the electric part of the action. It gives an exact invariant on a fixed contact and a separately measurable relative phase. The action below describes the earlier split.

**[Changing this first factor](split_price.md)** while keeping the magnetic shear cannot conserve a positively weighted free field quadratic plus a bounded term on every continuous input with nonzero charge transfer. A [one-contact test](neighbour.md) gives a finite comparison on the Level 3 chart.

## Choices and consequences

Use the inherited face incidence C, diagonal areas A, flux Φ = A B, bracket [Eᵢ,Φ_f] = iκ Cᵢf and regular oscillator representation with fixed central flux. Set h = 1/3, κ = 18, χ = h/(2κ) = 1/108 and g = π/4. The participating observers compare equal numbers of records. Neither the calendar nor the action unit follows from the ordering of their records.

On a selected matching M use the two successive generators

    H₁ = χ Σᵢ Eᵢ² + g Σₑ∈M (I−Sₑ)
    H₂ = χ Φᵀ A⁻¹ Φ
    U  = exp(−i H₂) exp(−i H₁).

The full exchange Sₑ at oriented i–j swaps the labels and translates Eₑ by qⱼ−qᵢ. Take the translation between the corresponding divergence sectors to fix Φ with no extra phase. In the electric representation use parallel copies of the circulation coordinates and derivative operators. Translation identifies the two affine spaces isometrically. The inverse is the same labelled swap. Every term preserves divergence minus the measured charge, since DC = 0 and the material increment is exactly the change of charge. A finite sum of bounded exchange terms added to the electric multiplication operator is self-adjoint on its domain.

On each of the two ordered unit intervals a Lagrangian for the release amplitudes ψ is

    Lⱼ = (i/2)(ψ† ∂τψ − (∂τψ†) ψ) − ⟨ψ,Hⱼ ψ⟩.

Vary ψ† with endpoints fixed to obtain i ∂τψ = Hⱼ ψ. Match the outgoing amplitude of the first interval to the incoming one of the second. The positive exchange term in the generator is (g/2) times the squared norm of (I−Sₑ)ψ. The parameter τ evaluates a factor. The two factors together give one comparison, with no detector between them. The strict repair and immutable outcome records supply preparation and readout.

The first factor leaves the electric links fixed when exchange is off and advances Φ by −h CᵀE. The second advances E by h C A⁻¹Φ. This recovers the entire inherited field operation. If the active links are true bridges, their rows in C vanish. The common exterior then factors and the active evolution is exactly the registered tree operation with the same held prices. For equal charges there is no electric increment and the permutations factor even on circuits. These limits check important earlier results.

**What is inferred.** This prescription follows if one keeps the magnetic factor, uses the two old terms additively in a single constant first generator with the old coefficients, and allows no extra terms. The restrictions themselves are new. Interleaving smaller pulses, adding a sector phase or using a different transverse dressing can have the same disconnected limits. [The first-contact receiver](FIRST.md) distinguishes an end-of-interval write. These results do not show uniqueness among all extensions or conservation of a single energy through calendar switching.

## Reduction using the three addresses

Prepare a lower at 10 compensated by colours held at 36, 39 and 74. The nonzero mean electric entries are −3 on 10–36 and −1 on each of 36–39 and 36–74. Mean face flux starts at zero. Use the c5 fluctuations on a coherent displacement. For the strict opening use the two words from the primary column with a double at 10 and vacancy at 11. Either collar gives the same relative minus sign. The sharp control keeps the lower at 10 with an upper at 11. The erased control replaces the upper by a vacancy in both alternatives. It retains their relative sign and electric write.

Orient A₁ = 10–11 and A₂ = 10–13. Write E = y + Jᵢ when the lower occupies address i. Here J₁₀ = 0, J₁₁ = 3 e_A₁ and J₁₃ = 3 e_A₂. This change of variables cancels the translations on both swaps. The independent circulation y is still present. It works because the selected matter edges form a tree and the other moving labels have charge zero. A material circuit could leave a net circulation after returning to its origin.

In the linear order 11–10–13 the two spectators keep their relative order on any hop of the lower. When the lower lies outside the active pair, the two spectators can swap. Resolve reversal of their order into signs σ = ±1. A specified order gives equal weights in the two sectors for the lower and field readings. With two vacancies only the positive sector is present. In either sector the exchange quadratic form on the active pair is g |ψ₁₀−ψ_tip|². The remaining address pays g(1−σ).

Factor off the free field evolution in y. Its electric factor commutes with the remaining first generator. At count t starting from zero the interaction generator has the exchange just described and diagonal entries

    0,  χ(9 + 6 F₁(t)),  χ(9 + 6 F₂(t)),

where Fⱼ(t) is the free y field on Aⱼ. This includes the idle link. The remote report at 0–3 has no direct J term. Subtract its freely evolving mean, −.03374512 at count four.

## Two ways of calculating the same readings

**Oscillators.** [Source calculation](vacuum.py) · [Four-count solver](flight.py) · [Outputs](flight.json) · [Random starts](balance.py).

For positive eigenvalue k and unit axis v of A⁻¹ᐟ² Cᵀ C A⁻¹ᐟ² put ν² = k(1−h²k/4). The [c5 preparation](../../../reciprocal_seam/openwave/row_04/quantum_flight/PROOF.md) gives the column of electric creation coefficients

    f(t) = C A⁻¹ᐟ² v √(κ/(2ν)) (1 − h²k/2 + i hν)ᵗ.

Each F is its free mean plus creation and annihilation terms. Keep the complex span of the eight sampled vectors on the two links over four counts by QR. The other directions remain in vacuum. Projecting the home vector onto this span suffices for its mean. For the Gaussian prescribed-drive control take real vectors with the real part of the same Gram matrix. All these field quadratures commute. Replacing inter-count correlations by zero gives the fresh control. Suppressing fluctuations gives the mean-only control.

**Contact histories.** [Independent path sum](histories.py) · [Recorded comparisons](histories.json). This calculation starts with the earlier measured columns of K = h² C A⁻¹ Cᵀ. The two-time Gram matrices of creation coefficients satisfy

    D₀ = √(K (I−K/4)⁻¹)/(4χ)
    D₁ = (I−K/2) D₀ + i K/(4χ)
    Dₘ₊₁ = (2I−K) Dₘ − Dₘ₋₁.

These follow from the rotation above. The imaginary part fixes the order-dependent phase. The response data give K. The bracket, normalization and vacuum are additional premises.

For one active pair let x be the fraction of the unit exponential spent at its tip. A path with no hop has its starting fraction 0 or 1 and phase exp(−ig). Put u = g√(x(1−x)). The continuous weights, before the electric phases, are

    changed endpoint     exp(−ig) i g J₀(2u)
    same endpoint       −exp(−ig) g² b J₁(2u)/u,

with b = 1−x for 10 and b = x for the tip. Here J₀ and J₁ are Bessel functions. For 2m+1 hops, integrating the ordered dwell times gives xᵐ(1−x)ᵐ/(m!)². For 2m+2 returning hops it gives b xᵐ(1−x)ᵐ/(m!(m+1)!). Multiply by (ig) per hop and sum. The third site spends the entire unit on its own arm and carries its spectator phase.

Each path has a displacement dₜ = −i 6χ Σⱼ xₜⱼ fⱼ(t) per interval. The ordered product has net displacement d = Σₜ dₜ with phase

    −χ Σₜⱼ xₜⱼ(9+6 meanₜⱼ) + Σₜ<ᵤ Im(dₜ† dᵤ).

For paths d and e ending together multiply by the coherent overlap exp(d†e − (‖d‖²+‖e‖²)/2). A terminal field insertion contributes the sum of the annihilation value on the ket and its creation counterpart on the bra. This gives a finite source-derived influence on the matter histories. Dropping the imaginary correlations changes the prediction. Six-point Gauss–Legendre integration per continuous variable agrees with the oscillator method to 3 × 10⁻¹¹ on the saved checks for all four counts. This agreement is a numerical control.

## Error from the occupation cutoff

Use total occupation N ≤ 9, giving 24,310 oscillator words per address at eight modes. In a frame removing the number-preserving terms the norm coupling sector n to n+1 is at most r√(n+1), with r = 6χ maxⱼ ‖fⱼ‖. The address projectors are orthogonal. Write R for integrated r. Starting from vacuum, bound sector norms of the projected evolution by the nonnegative ladder expansion of exp(R(a+a†)) on vacuum. The n-th entry is exp(R²/2) Rⁿ/√(n!). This follows by commuting the two exponentials, or differentiating the entries. Extending the positive series to all sectors can only increase the bound.

Duhamel's formula for the missing coupling out of sector N integrates r√(N+1) times that sector's majorant. Bounding the exponential by its final value gives

    ε ≤ exp(R²/2) Rᴺ⁺¹ / √((N+1)!).

For a unit interval the order-32 Taylor remainder is at most L³³/33! for the self-adjoint projected generator of norm at most L = 2g + max |diagonal price| + 2r√N. Sum the four tiny tails with the product correction bounded by 10⁻¹². At count four R ≤ .544933. Probability error is bounded by 2ε+ε² with the vector tails included. For the exact and cutoff unitary evolutions, the commutator with number gives d⟨n⟩/dt ≤ 2r√⟨n⟩, hence √⟨n⟩ ≤ R. The home quadrature on either vector has norm at most ‖f_home‖(R+√(1+R²)). Apply Cauchy–Schwarz on both sides, bounding the polynomial tail separately by the projected quadrature norm ≤ 2‖f_home‖√(N+1).

The rounded allowances are 2.82 × 10⁻⁶ for probabilities and 8.5 × 10⁻⁶ for the remote mean through count four. They cover the analytic truncations. Floating-point arithmetic is checked by replication, without interval certification. Second moments in the [area comparison](AREA.md) have a separate convergence check.
