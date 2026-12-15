# A local action for the measured exchange frequencies

**The seven holders can calculate every relative frequency from the order and strength of their contacts. They can test each of the six nonzero answers against an interference reading at a single leaf.** Each pre-contact odd rate is a derivative of the corresponding frequency. Even the complete list of those rates can miss a change in the mean frequency of a mixture.

[Registered contacts](seven_flow.md) · [Beats at A](edge_action.json) · [Calculation](edge_action.py) · [Tests](test_edge_action.py) · [Local certification](leaf_clock.md) · [Mixed preparations](guide_balance.md)

## What the observers compare

Use the same seven [records](seven_registration.json) from release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Each holder counts its own continuing writes from matched release, including waits. This is a prepared follow-up. Use one colour 2 among six colours 1, equal charges, both exterior contacts fixed at G, and equivalent fresh copies. The common electric phase drops out of the comparisons.

The registered sweep from five to nine uses CD and BF together, then DE and AB, then DG, then BC. At each listed visit measure the odd probability p on a fresh copy. Both endpoints use the same uniformly random one of [four colour bases](one_visit.md#2a--three-frequencies-from-one-record-format). Then p = 1 − 2 Pr(match). On other copies prepare the uniform mode b and a calculated orthogonal mode v coherently as (b+ξv)/√2 at five. Choose the phase of v so its component at A is positive. For ξ = 1, −1, i, −i let h be the terminal probability of seeing the mark at A after k whole sweeps. Keep every trial. The prediction is

    (h₁ − h₋₁) + i (hᵢ − h₋ᵢ) = 2 v_A exp(ikω) / √7.

The [receipt](edge_action.json) gives those four readings at five, nine and thirteen. Tests repeat the comparison at E, F and G. The phase increment is measured modulo a turn. Its branch below is fixed by continuously turning on the interaction from zero. That convention uses the calibrated generator in the specification. The preparation and phase control are supplied. No clock in seconds is inferred.

## From the registered turns to the action

This derivation works on any finite tree in the equal-charge one-mark sector with one visit per edge per sweep, in any fixed order. Orient each contact e arbitrarily. Put a +1 and a −1 at its endpoints in column dₑ of D. In the following formulas ψ represents a pure preparation and quadratic readings extend by averaging to mixtures. There is no need for anyone to read an amplitude directly.

The [contact](../../SPEC.md#the-local-comparison) is I + (exp(−iθₑ)−1) dₑdₑᵀ/2 in this sector. In v4 θₑ = π/2. Allow 0 < θₑ < 2π in the derivation to distinguish the action's derivatives. Let wₑ be the amplitude lost at the positive endpoint during that contact. Then

    wₑ = (1 − exp(−iθₑ)) dₑᵀ (ψ − Σ_{j<e} dⱼ wⱼ) / 2.
    B = DᵀD = 2I + L + Lᵀ,     L strictly lower triangular,
    H = diag(cot(θₑ/2)) + i(L − Lᵀ)/2,
    C = B/2 − i H = I + L − i diag(cot(θₑ/2)).
    Cw = Dᵀψ,       ψ′ = ψ − Dw,       F = I − D C⁻¹ Dᵀ.

The triangular equation is just the ordered product. Only contacts sharing an endpoint couple in B or H. Reversing an orientation changes its column and its variable by the same sign. The tree makes D injective, hence B positive definite. The uniform mode is the only fixed vector up to scale since Dw=0 implies w=0 and Dᵀψ=0.

For Fψ = zψ with z = exp(−iω) ≠ 1, substitute ψ = Dw/(1−z). Vary the real quadratic action

    S_ω(w) = w† [ H − cot(ω/2) B/2 ] w.

Its stationary equation is exactly Cw = Bw/(1−z), in both directions. This supplies a local spectral action without taking a logarithm of a fitted evolution matrix. All excited frequencies have a representative in (0,2π). Turning on all angles proportionally from zero selects this interval because the leading generator D diag(θₑ) Dᵀ/2 is positive on the nonuniform sector and no excited phase can cross the unit eigenvalue for positive angles below 2π.

**Time description.** On successive sweeps the same rule gives Cw₊ = −C†w. A real action over the compared sweeps, with endpoints fixed, is the sum of

    Im(w† H w₊) + ((w+w₊)/2)† B ((w+w₊)/2).

Define R(w,w₊) = B(w+w₊)/2 − iH(w₊−w). The interior variation gives half the sum of the two adjacent residuals. One initial registered transition R=0 is required, after which all residuals vanish by induction. Without this condition w,−w,w,… also extremizes the action. The test exhibits this extra solution and rejects it with the registered first turn. The uniform component is constant and recovered separately.

## Frequencies, slopes and order

For x = cot(ω/2), the exact determinant of 2H − xB on this guide is

    7 x⁶ − 96 x⁵ + 393 x⁴ − 640 x³ + 381 x² − 32 x − 5.

It has simple roots, one negative. The relative phases in radians per four writes are 0, 0.247340, 0.795955, 0.919572, 1.443575, 2.723613 and 3.294724. The last exceeds π. A cosine without an orientation would give the opposite sense of rotation.

For a normalized solution, the derivative of the action at fixed w with respect to ω is ‖Dw‖²/(4 sin²(ω/2)) = 1. Its negative derivative with respect to θₑ is |wₑ|²/(2 sin²(θₑ/2)) = pₑ. Differentiating stationarity along a simple mode thus gives **∂ω/∂θₑ = pₑ**. The numerical derivative check independently varies the actual turns in the forward evolution. These off-nominal controls do not change the registered law.

**Why the spectrum survives a reorder.** The characteristic polynomial coefficients are signed traces on the exterior powers. On the one-mark space a swap P has one minus direction, with all other directions plus. For α+β=1, taking any exterior power of αI+βP therefore gives αI+β(∧ᵏP). On expanding the product, each term uses a subset of the edges at most once. These edges form a forest. Each successive swap joins two previously separate components, merging their permutation cycles. The result has one cycle per component, so its cycle type, hence every exterior trace, is independent of order. The scalar coefficients also depend only on the chosen subset. This proves invariance for arbitrary individual angles. On simple branches it also fixes the corresponding pₑ by differentiation. The calculation checks all 720 orders with unequal angles. Reordering can still change motion from a fixed launch. A different tree changes the frequencies in the control.

## Scope and replay

This is a source-derived finite action for one interacting sector. Its phase scores are relative to the uniform mode. They have no established conversion to rest energy, regional stress or proper time. The action provides no spacetime variation by itself. The [regional test](guide_entropy.md) asks whether its measured changes predict calibrated entropy slopes.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.edge_action"
.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_edge_action"
~~~
