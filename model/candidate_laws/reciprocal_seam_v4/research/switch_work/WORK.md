# Why the registered work has no uniform ceiling on unrestricted ordered trees

**For the family of finite trees with assigned priorities and arbitrarily long matched release records, cumulative signed switching work is unbounded above.** The same four adjacent singles start every trial. The result is a computer-assisted counterexample to a uniform estimate over this family. It uses the [registered generator](../../SPEC.md#the-local-comparison), including exchanges between occupied neighbours. It concerns neither a fixed finite archive nor a typical random order.

[Observer readings](README.md) · [First ten sweeps](early.py) · [Wave calculation](flight.py) · [Numerical margins](flight.json) · [Second basis](independent.py) · [Tests](test_switch.py) · [Lean inequalities](Work.lean)

## Family of experiments

Join four holders in a path numbered 0 to 3. Give each an outward arm with sites x = 0,1,2,…, where x = 0 is the holder itself. These are trial indices. The maximum degree is three. Place the lower at 1, the three colours on 0,2,3 in their normalized alternating combination and vacancies elsewhere. No exterior charge. The three central links have signed readings 1,−2,−1 in thirds. Arm readings start at zero. This is the [earlier compact input](../registered_persistence/SIZE.md#a-bound-independent-of-the-walls) with the lower second. No position or momentum profile is fitted.

Visit the arm bonds starting at even x in layer 0 and odd x in layer 1. Visit core edges 01 and 23 in layer 1, then 12 in layer 2. Put an increasing-priority continuation at the far end of one arm to extend the sweep to T layers. [The constructor](schedule.py) uses the original earliest-layer algorithm. The endpoint of the alternating segment can be beyond 2n+1 on every arm for any desired n sweeps. Nothing starting at the core can reach the continuation in those sweeps. The observers there can nevertheless affect the number of matched waits in the repeated order. The specification charges **every link during every layer**, even when no local contact is active.

The question is whether constants independent of n, T and tree size bound the mean accumulated work. A delay or priority cap independent of size would change that question. No assumption is made that a deposited 16-bit priority field realizes this unbounded family.

## The phase of a sweep

Let D = Σ f²/108 and g = π/4. Move the electric phases to the left. For an edge in zero-based layer r the remaining block is

    Vᵣ = exp(i(r+1)D) exp(−i(D+g(I−S))) exp(−irD).

Only the active edge price enters, because a swap changes only that link. For the two words with squared readings a and b put d = (b−a)/216 and w² = g²+d². From the first word the stay and transfer amplitudes are

    exp(−ig−id) (cos w + i d sin(w)/w),
    exp(−ig+i(2r+1)d) i g sin(w)/w.

In the accessible part of a sweep the product V of these blocks is independent of T. The physical map on that part is exp(−iTD) V. Equal colours have identical charge. The alternating sign therefore persists throughout. Sorting the colour addresses contributes a minus for every odd reordering. In particular two neighbouring colours acquire exp(−2ig) in V. The [first implementation](early.py) uses exactly this basis with every other lower and vacancy exchange included.

First study V alone on four infinite half-lines joined by the core. This is an auxiliary limit. Each layer is a finite-depth unitary on the four-stock space. We return to **integer** T and finite trees below. No one has to implement an exactly commensurate phase.

## A comparison that escapes the junction

For the moment put one charge q on an independent infinite line. On its eventual outward arm one extra occupied step costs b = q²/108. In the phase-removed block use

    w² = g²+(b/2)²,   s = g sin(w)/w,
    c = exp(−ib/2) (cos w + i(b/2) sin(w)/w).

In cell j use sites 2j, 2j+1 and a factor exp(ikj). Removing exp(−ig) from each layer leaves

    A = [ c                 i s exp(−ib/2)    ]
        [ i s exp(ib/2)     conjugate(c)      ]
    B = [ conjugate(c)      i s exp(i3b/2−ik) ]
        [ i s exp(ik−i3b/2) c                 ].

Take k = π + 2b + δ, ω = 2 asin(s sin(δ/2)), −π < δ < π. Put a = cos(ω/2), d = √(s²−sin²(ω/2)). Direct multiplication gives

    BA (1,z)ᵀ = exp(−iω) (1,z)ᵀ,
    z = i c exp(i(b+δ)/2)/(a+d),       dω/dδ = d/a = v,
    (A(1,z)ᵀ)₀ = c exp(−iω/2)/(a+d).

For |ω| ≤ L = 1.53 set y = πω/L and

    h(ω) = cos³(y/2) Σ_{ℓ=−12…12} hℓ exp(iℓy).

Use zero elsewhere. The [25 complex coefficients](flight.py) are the displayed decimal rationals. They were chosen after inspection to find a large outgoing component with little later overlap at the junction. This choice only improves the lower bound on a probability. No pulse, charge, contact, stopping rule or detector is adjusted by those coefficients.
The outgoing test vector at sweep t is the integral

    φₜ(j) = exp(−2igt) ∫ h(ω) exp(ikj−itω) (1,z)ᵀ dω/(2π).

This vector tests a component of the **unchanged sharp launch**. It is neither the launch nor an intervention during flight. Both q² = 1 and 9 give .70 < s < .708, and s² > .499. On the support v > .18 and v ≤ s. The squared norm is ∫ h² 2v/(1+v) dω/(2π) by change of variable, since 1+|z|² = 2/(1+v). The two squared norms are .9980011 and .9982588 or less before allowing .00001 numerical error, as bounded below.

As t grows the norm on sites x < t/3 tends to zero. Indeed in the δ integral, for j < t/6 the phase derivative j−tv has magnitude at least a positive constant times t+|j|. One integration by parts bounds each component by C/(t+|j|). The derivative of v is bounded on this support and the endpoint terms vanish. Summing the squared estimate proves the assertion including negative sites.

Take a tensor product of one q = −3 test on arm 1 and q = 1 tests on the other three. Restrict to nonnegative sites on all arms and embed with the alternating colour sign in increasing **arm** order. Call this contraction R and the product Φₜ. For these configurations the three connecting fields are fixed and each moving charge sees just its own arm price. A comparison vector has norm at most one. Any two distinct arms with x ≥ t/3 are separated by at least 2t/3 links.

## Bound all future interference with the core

Write uₜ for the Fourier coefficient of h and pₜ(q) for that of h c exp(−iω/2)/(a+d), both with exp(−itω) and measure dω/(2π). Restriction commutes with A. At B the only missing bond is (−1,0). The positive-side difference between leaving site 0 alone and using that bond has norm

    |pₜ(q) − exp(−ig) uₜ₊₁|.

Tensor telescoping bounds the four-arm error by the sum of the four such terms. The central gates commute with B on its retained bonds. On the ideal restricted output they act trivially unless some arm has a charge at x = 0. The norm there is at most 2|uₜ₊₁| by summing four probabilities. The whole central unitary minus identity costs at most twice that norm. Thus

    ‖V RΦₜ − RΦₜ₊₁‖ ≤ Σ_arms |pₜ(q) − exp(−ig) uₜ₊₁| + 4|uₜ₊₁|.

No assumption about the actual number of particles left in any arm enters this inequality. Unitarity and the triangle inequality bound the decrease of |⟨Vᵗψ,RΦₜ⟩| by the same quantity even when the actual signal returns through the junction. The finite calculation and tail estimate below give

| Contribution | Computed magnitude | Margin used |
|---|---:|---:|
| Overlap after 10 sweeps | .26486651781 | > .264 |
| Missing bonds at t = 10 through 32,767 | .00357196791 | Together with junction < .0115 |
| Junction at the same counts | .00318578460 | Included above |
| t ≥ 32,768 | ≤ .00001909727 | < .0001 |

The overlap therefore exceeds .252 at every subsequent sweep. This lower bound uses destructive interference as the worst case.

## Finite trees and actual switching work

On the n-sweep cone, at sweep j the arms have support through 2j. At most 8j+3 links can carry nonzero readings, each of magnitude at most 3. Choose integer T ≥ 3 and integer m with

    |T−216πm| Σ_{j=1…n} (8j+3)/12 < .001.

Arbitrarily good such returns exist by the pigeonhole principle applied to fractional parts of 216πm. The diagonal exp(−i216πmD) is identity since the electric squares are integers. By telescoping the two evolutions on the n-sweep cone, the norm error is below .001. This requires no control of links outside that cone. The comparison vector need not fit the finite tree. Extend the finite physical vector by zero into the infinite space when taking the overlap.

For sufficiently large n the part of RΦₙ outside the event of four distinct arms at x ≥ n/3 has norm at most .001. Consequently the projection of the actual signal onto that event has norm greater than .250 and its probability is greater than **1/16**. For any fixed aperture choose n large enough that 2n/3 exceeds it. The probability of remaining inside is then less than 15/16 = **93.75%**. This contradicts a uniform 94% size guarantee on the unrestricted family, even though the alternating sign survives. The 94% level is an earlier research benchmark. No such numerical threshold is required by the published row.

The nonzero-link component carrying any of these charges has total charge zero. No proper nonempty subset of the four is neutral. Therefore the measured diameter is at most the sum of squared link readings. At the first matching of the next sweep the exchange cost is nonnegative, so with E₀ = 6/108 + 4g the cumulative signed mean switching work in bridge units obeys

    Wₙ = 6(⟨D + K_first⟩ₙ − E₀) > n/432 − 6E₀.

This identity sums differences between the incoming and outgoing matching prices at the same boundaries, using conservation during each layer. It makes no claim about a reservoir already recording that work. [Lean](Work.lean) verifies the scalar induction, probability implication and final bound. The construction of V, the integral argument and the computer arithmetic below are separate parts of the proof.

## Error and independent reproduction

[flight.py](flight.py) takes 262,144 equispaced frequencies. It evaluates the temporal coefficients through 32,768 by a radix-two transform and the 21 spatial coefficients of each arm at t = 10 directly. For the norm use the mean of |h|² 2d/(a+d). These estimates use the analytic pieces of each integrand with zero extension. The function and its first two derivatives join continuously because h has a cubic zero.

* For temporal integrands and the norm, take complex disks of radius .03 about the support. The change of sin²(ω/2) is at most .03 cosh(.03)/2. The real gap s²−sin²(.765) exceeds .020, so d stays on the positive-real-part branch and Re(a+d) > .72. The sum of absolute harmonic coefficients is below 108. Thus |h| ≤ 108 cosh³(.03π/(2L)) exp(12π × .03/L) < 230. Bound each temporal integrand by 500. In the norm continue |h|² as h(z) times the conjugate of h evaluated at the conjugate argument. Each factor obeys the same bound and |2d/(a+d)| < 3, so use 200,000.
* For the spatial integrands use radius .005. The factor exp(iδ/2) = (d+i sin(ω/2))/s has derivative of modulus below 5 there, hence modulus at most 1.025. Its power is at most 21. Also |h| < 125 on those disks, |exp(−10iω)| ≤ exp(.05), and the odd coefficient adds a factor at most exp(.005/2)/.72 apart from that power. Use the bound 500.
* For any of these magnitude and radius pairs M,r put Cⱼ = j! M/rʲ. Cauchy's estimate bounds the corresponding derivatives by Cⱼ. Integrate five times by parts on the compact support. The third and fourth derivatives can have endpoint jumps. At nonzero frequency k bound the coefficient by C₃/|k|⁴ + (C₄+C₅)/|k|⁵, since the endpoint factor is 2/(2π) and the interval length is below 2π. The sum over t ≥ T = 32768 is at most C₃/(3(T−1)³) + (C₄+C₅)/(4(T−1)⁴). Multiply by twelve for all terms in the error bound. For the alias sum at any retained frequency use four times the coefficient bound at k = 262144−T, by comparison with the sum of inverse fourth powers. The resulting temporal, spatial and norm errors are below 2 × 10⁻¹³, 2 × 10⁻¹⁰ and 10⁻¹⁰ respectively.
* Arithmetic assumes ordinary binary64 round-to-nearest, unit roundoff below 1.12 × 10⁻¹⁶ and correctly rounded square root. [unit.py](unit.py) uses degree 32 and 33 Taylor polynomials for |x| ≤ π. The omitted term is below 10⁻²⁰. The absolute term sum is below 24. Even 100 rounded operations per term allow 4 × 10⁻¹³ per complex phase including argument rounding. On the real support d > .14 and a+d > .86. Propagating phase errors through the 12 powers and the harmonic sum with absolute weight below 108 allows 10⁻⁹ on h. For d the two squares and square root amplify the absolute input errors by less than 12 together. Division by a+d, products with h and the factor exp(−iω/2) then allow 5 × 10⁻⁹ per temporal integrand. Each of 18 butterfly stages averages two inputs with a unit factor. Even allowing modulus 130 per input and the full phase error at each stage leaves the coefficient error below 10⁻⁸. Use 12 × 32768 × 10⁻⁸ for their total contribution.
* For spatial samples the additional 21 powers of the unit momentum factor and 20 time factors contribute below 10⁻⁶ including summation. For the norm the product of the two envelopes and 2d/(a+d) contributes below 3 × 10⁻⁶. Even serial summation of 262144 terms of modulus below 20000 adds below 10⁻⁶ to the mean. Use 10⁻⁵ for each norm squared and 2 × 10⁻⁶ per spatial coefficient. Replacing four truncated vectors costs at most 4√21 × 2 × 10⁻⁶ × (1+√21 × 2 × 10⁻⁶)³.
* In the ten-sweep cone, each contact is a direct sum of two-word rotations or a scalar. The phase arguments have magnitude below π. Each block error including the two complex products per output is below 10⁻¹⁰ by the same phase bound. Fewer than 500 successive factors and one inner product on 21⁴ positions fit the additional 10⁻⁵ overlap allowance. No small amplitude is dropped.
* [independent.py](independent.py) orders colours by branch, pays the full link price at each layer and uses direct two-by-two matrix exponentials. It checks the entire separated projection at sweep ten. It independently integrates in momentum using the eigenvalues and eigenvectors of the product of the two physical rotations. This replay is an arithmetic check, separate from the analytic tail.
