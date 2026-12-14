# Equal contact records can require different enclosed masses

**On a matched proper volume and the stated ceiling and radial bounds, the second preparation must enclose more mass somewhere.** With c = ℏ = 1 and second areal radius R, the required increase times R exceeds .000806. Equal total masses remain possible.

[Calculation](contrast_mass.py) · [Receipt](contrast_mass.json) · [Independent checks](test_contrast_mass.py) · [Exterior comparison](../row_27/contrast_exterior.md)

## 2a · What the contact histories distinguish

Use the [Level 4 bridges](shared_relays.md) 291–290–481–483–480 from release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Use A for the reference and B for the rival through lag two in the [history receipt](lag_reserve.json). These are supplied stationary mixtures in the common two-colour-plane family. At the simulated resolution they agree on both active parities and all [two-reading settings](lag_reserve.md) through two elapsed records. A third record can distinguish the mixtures. The [signed pulse](../row_27/signed_cost.md) also distinguishes the underlying replacement-matched control.

Take the listed integer weights divided by 10¹⁰ as the preparations. The [multiplicities](branch_bounds.md) give H = Σ pᵢ log(dᵢ/pᵢ). Bounding each logarithm by a rational series after removing powers of two gives

    .0032129507 < H_B − H_A < .0032129508 nats.

The interval applies to these specified weights. Realizing or estimating them imperfectly requires a separate error allowance. The gain floor .0032129 leaves a small rounding margin.

## 2b · Which source contrast follows

Require an independent identification with the complete bulk entropy at **equal proper volume**, a common area calibration η = 1/(4G) and the [finite ceiling inequality](outer_ceiling.md#2b--the-shorter-theorem-route). Assume the actual unused capacity of A, allowed excess of B and all correspondence and measurement errors together are below .00060234 nats. This is a hypothesis. The contact histories do not establish it. With d = .0032129 − .00060234 = .00261056 the ceiling gives

    d < π(R_A² − R²)/G,    R = R_B.

Require regular static spherical reconstructions satisfying the [rest equation](ceiling_mass.md), common G and common Λ ≥ 0. At areal radius r write y = dr/dℓ for proper radial distance ℓ. Assume .99 ≤ y ≤ 1, with all material and supports included in nonnegative density ρ,

    y² = 1 − 2Gm(r)/r − Λr²/3,    m′ = 4πr²ρ,    m(0) = 0.

Write Δm = m_B − m_A at the same r. The volume of A's shell from R to R_A equals the excess volume of B over A inside R. Across that shell d(area)/dV = 2y_A/r ≤ 2/R. Rationalizing 1/y_B − 1/y_A cancels the common Λ term in the numerator. Hence

    d < (4π/R) ∫₀ᴿ r Δm(r) / [y_A y_B (y_A+y_B)] dr
      ≤ π R sup₀≤ᵣ≤ᴿ Δm(r) / .99³.

The second line uses the nonnegative supremum before bounding the denominator. With π < 355/113 this requires **R sup Δm > .00080628**. An identical cumulative mass profile on the common interval fails.

For M_A = m_A(R_A), M_B = m_B(R), put

    D = m_A(R_A) − m_A(R) + ∫₀ᴿ max(0,m_A′−m_B′) dr.

Starting at the radius of the maximum, the decrease through R cannot exceed that integral. Subtract A's extra shell once. Thus **R(M_B−M_A) > .000806 − R D**. A sufficiently small independent bound on D would force the total mass ordering used in the [exterior test](../row_27/contrast_exterior.md). No such redistribution bound, proper-volume match or measured mass is supplied by these records.

## Control with identical total masses

For geometry alone take G = R = 1, Λ = 0 and x equal to r divided by each ball's own rim radius. Set

    1/y_A = 1 + a x²,    1/y_B = 1 + b x² + c x²(1−x²),
    a = .008,    b = .00800416,    f(t) = [1−(1+t)⁻²]/2,
    R_A = k = f(b)/f(a),    c = (35/6)[k³(1+3a/5)−1−3b/5].

The total masses are k f(a) = f(b), and integrating 3x²/y gives equal proper volumes after multiplying A's integral by k³. Both y exceed .99. For U = 1/y, twice the mass derivative times U³ equals U³−U+2xU′. In B this is at least 6(b+c)x²−10cx⁴ ≥ 0 since 3b > 2c. A follows with c = 0 and b replaced by a. A regular static completion can use zero radial pressure, (log N)′ = m/(r²y²) in r and tangential pressure ρr(log N)′/2, matching the lapse at each rim to the same vacuum exterior. The area loss in entropy units exceeds .003229 and Δm(.75) exceeds .00164. This control meets even the full calculated gain while the exterior mass contrast vanishes.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.contrast_mass"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_contrast_mass"
~~~
