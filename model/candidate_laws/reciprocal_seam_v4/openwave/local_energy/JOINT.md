# Can the earlier joint electric pulse conserve a higher-order field energy?

[One-contact energy discrepancy](../joint_field/ENERGY.md) · [Separate pulses](INVARIANT.md) · [Two remote contrasts](RANK.md)

**For the joint electric exponential, a conserved reading with a tempered kernel supported on the diagonal in translated electric coordinates must be constant in the specified sector.** This includes arbitrary finite differential corrections involving both electric and magnetic quadratures with polynomially bounded smooth coefficients and derivatives. It is an analytic implication on the same 101 Level 1 circuit links. It uses the [exact field rank certificate](invariant.json). It places no condition on invariants with kernels that translate the electric coordinate, including general functions of the complete step.

The observation being tested is equality of the mean of a proposed energy before and after one specified contact, on every allowed test vector in the regular representation. The argument concerns all Schwartz inputs on the fixed two-word sector. For the additive energy the [equal mixture](../joint_field/ENERGY.md) is already a concrete failure. This stronger argument supplies no single experiment ruling out every observable at finite precision.

## Polynomial reduction

Use the coordinates, bracket, domains and fixed central data of [the separate-pulse proof](INVARIANT.md#operation-and-scope). On a nonbridge let x = yₐ be the active component, including its fixed central value. Its transverse linear part is nonzero. The proposed step is U = B D with

    D = exp(−i[χ E² + g(I−S)]) = exp(−iα(y)) exp(−i w n)
    α = χ y² + d + g,        d = χJ(x+J/2),
    w² = d²+g²,              n = (−g X − d Z)/w.

X is the swap and Z has diagonal (1,−1). Both g and J are nonzero. The second form uses the translation that makes the swap a word-only matrix. A conserved form H obeys B† H B = D H D†. The right side preserves diagonal kernel support. The [two commutator argument](INVARIANT.md#why-invariance-forces-a-polynomial) gives H and B† H B polynomial differential operators on the transverse coordinates. This step uses only the scalar magnetic shear and invertibility of its drift on those coordinates.

## Two axes must commute with the reading

Let P₊ and P₋ denote the spectral projectors of n. Conjugate the last identity by the scalar exp(iα). That conjugation preserves polynomial differential operators. Expand the word factor as the sum of exp(∓iw)P₊,₋. Move every derivative to the right. The two off-diagonal blocks have coefficient functions exp(±2iw) times algebraic functions of x and polynomial functions of the other coordinates. Differentiating a phase adds only algebraic factors after that phase is removed. The two diagonal blocks have algebraic coefficients.

No nonzero off-diagonal contribution can combine with these terms to make a polynomial. To see this, fix the other coordinates and continue in the complex x plane on a branch near infinity with w asymptotic to d. All the algebraic coefficients here are rational in x and w. A nonzero such coefficient has a finite leading power at infinity. Along one imaginary ray one exponential grows faster than all powers while the other decays. Along the opposite ray their roles reverse. The real identity continues to those rays around the two branch points. Thus every coefficient of each exponential vanishes. This argument applies after derivatives have acted on the right phase as well. Multiplying back by the inverse phase gives P₊ H P₋ = P₋ H P₊ = 0 as operator identities.

Consequently [H,n(x)] = 0. Both D and n are commuting multipliers, so [B† H B,n(x)] = 0 too. Therefore H commutes with n(x) and n(x−lₐ), since the inverse magnetic shear takes x to x−lₐ with l = h C A⁻¹ Φ. The latter has a nonzero momentum component on this circuit.

## The two leading degrees are scalar on the word

Take Weyl symbols using total degree of coordinates and momenta. Write Hₘ for the nonzero homogeneous part of highest degree m. Work along rays away from the two hyperplanes where either linear argument above vanishes. There both normalized axes, after fixing a constant overall sign on a cone, have leading matrix Z. Their next terms are the same nonzero multiple of X divided by the respective linear argument. These reciprocal functions differ on an open set.

In either commutator, all terms involving symbol derivatives of the axis start at degree m−3 or lower. A first derivative of an axis starts at degree −2, and a first derivative of H has degree at most m−1. This degree count can also be obtained by commuting the polynomial factors across the one-variable functions using their scalar canonical commutators. The expansion terminates on the polynomial side.

* Degree m gives [Hₘ,Z] = 0. Subtract the two equations at degree m−1. Their difference forces [Hₘ,X] = 0. Hence Hₘ is scalar in the two words, and [Hₘ₋₁,Z] = 0.
* At degree m−2 the next axis terms commute with the scalar Hₘ. Subtract again to find [Hₘ₋₁,X] = 0. Thus this degree is also scalar. Missing homogeneous parts are understood as zero.

Polynomial equalities on the open cone extend everywhere. The argument includes m = 0, where it already proves the conclusion.

## Why positive degree is impossible

Suppose m > 0. In each P₊ or P₋ block the phase acts, through degree m−1, by the momentum shear generated by α ± w. The two leading scalar degrees sum across the projectors before any derivatives of projectors are needed. Equivalently, first use P₊ H P₋ = P₋ H P₊ = 0 and expand H as a sum of P₊ H P₊ and P₋ H P₋. Through those two degrees only first derivatives of the phase difference matter. Along a generic ray the derivative of w tends to that of ±d. The two effective phase polynomials are therefore χ y² and χ ‖y+J eₐ‖² up to constants and lower-order errors. Their assignments to the two words follow from n tending to ±Z. Corrections to the projectors of order minus one multiply the same leading scalar term and cancel in their sum.

Write the homogeneous free map as T₀, including just the transverse axes, as in the [field rank proof](INVARIANT.md#why-the-field-reading-must-also-be-constant). Pulling conservation back to the input, the top equation gives Hₘ(T₀ ξ) = Hₘ(ξ). Subtract the two diagonal equations one degree below. Their common degree m−1 polynomial cancels and the remaining term says

    ∂_v Hₘ(T₀ ξ) = 0,   v = (T₀−I)(J eₐ,0).

Indeed the two branch updates differ by adding J eₐ before the free motion and subtracting it afterwards. In full coordinates T₀⁻¹ v = (0,−hJ Cᵀeₐ), the same momentum shift found by differentiating the two electric phases. Fixed central data cancel. The leading invariance then kills the derivative along every T₀ⁿ v. Their [52-dimensional span](INVARIANT.md#why-the-field-reading-must-also-be-constant) is the whole transverse phase space on all 101 circuit links. The polynomial Hₘ must be constant, contradicting positive degree.

This proof uses algebraic identities on the regular field representation. The numerical and modular checks establish the chart premises. They do not constitute a machine formalization of the operator argument. The [magnetic preparation](RANK.md#a-positive-energy-control-that-evades-the-two-count-test) and [fixed-contact conjugation](CONTACT.md#a-working-balance-on-one-fixed-contact) change U. A measurement that shifts the translated field, an apparatus doing work, conservation only after a full sequence of contacts, or a restricted physical input family also requires a different argument.
