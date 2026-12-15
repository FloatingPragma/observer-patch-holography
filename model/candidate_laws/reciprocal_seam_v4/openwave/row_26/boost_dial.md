# Can three observers use the same instantaneous metric?

**No single metric change reproduces the proposed finite-window clock at one common event.** Even the best fit misses at least one sign-averaged reading by more than the size of the entire rest response. The test uses three speeds along one line. No Newton constant or direct measurement of a pull enters.

[Clock statistic](modular_dial.md) · [Wave propagation](boost_dial.py) · [Results](boost_dial.json) · [Checks](test_boost_dial.py) · [Sharp three-speed proof](BoostDial.lean) · [All positive durations](WindowDial.lean)

## 2a · Keep the source and the meeting fixed

C, B± and D± meet at m=1/6, **r**=0 in the supplied unit de Sitter vacuum. C is at rest in the expanding chart. On the same spatial axis B and D have Lorentz factors 7/6 and 5/4 relative to C. Average opposite velocities at each speed. Each observer uses their own geodesic past of vacuum duration s=log 2, the same [six scalar launches](current_ball.md) and identical passbands in the flat rest frame of their diamond. Time reversal conjugates the phases and leaves the number probabilities fixed. Every comparison uses fresh copies. The largest directional delay is 5/6, within the prepared interval. Compare each change to its own matched reference.

Write c=cosh s, D=c−γ sinh s. The past tip has m′=m/D and displacement of magnitude m√(γ²−1) sinh(s)/D. The execution integrates the geodesic and projects the six polynomials separately. In the flat conformal chart the half-duration R of the timelike chord and its boost Γ satisfy

    R²=m²(c−1)/(2D),     Γ²=(1−D)²/[2(c−1)D].

The independent analytic check uses the difference of the two launch covariances, −[(Δm)²+|Δ**r**|²/3]/2. Its mixed derivative T=diag(1,1/3,1/3,1/3) has zero Lorentz trace. In the chord frame T′₀₀=(4Γ²−1)/3=Σ T′ᵢᵢ. Thus the central clock and the **sum** of the three spatial gradient responses each acquire this same factor. In detail the scalar bilinear coefficients of the constant times quadratic term and the squared linear term are −T′₀₀/2 and T′₀₀. The quadratic square cancels. For the gradients only the constant squares survive. This proves exact scaling as R⁴T′₀₀ at each finite resolution with identical gradient filters. The vacuum variance is the same at each speed.

| Lorentz factor | Rate slope divided by the rest slope |
|---|---:|
| 1 | 1 |
| 7/6 | 352/81 ≈ 4.34568 |
| 5/4 | 1184/125 = 9.472 |

The computed ratios agree at resolutions 2, 4 and 6. A fixed positive scale or common sign change cancels.

## 2b · What one metric requires

At fixed identified displacement the fractional duration change for unit tangent u is −δg(u,u)/2. Reversing the spatial component removes the time-space cross term. Every local metric therefore gives A+Bγ² on this line. The weights (29,−81,52) annihilate every such triple. Their measured combination on the supplied waves is **21193/125** in rest units. The sharp uniform discrepancy is at least 21193/20250 ≈ 1.04657, rising to 21193/16625 ≈ 1.27477 when the rest value is exact. The [finite proof](BoostDial.lean) includes attaining lines. Independent errors on each normalized reading below the first bound preserve the incompatibility.

**Changing the duration cannot restore a local rate.** For arbitrary s>0 within the prepared domain set r=exp(−s), z=(1−r²)/(2r²), v=1−z(γ−1)>0, a=r(c+3). The ratio to rest is B/[3r(c−1)] with

    B=2/v³−a/v²+2r²/v.

The [derivative proof](WindowDial.lean) establishes γB″−B′>0 for γ≥1. The second derivative in γ² is this expression divided by 4γ³. Thus every positive-duration response is strictly convex in γ². Positive mixtures with common, speed-independent weights preserve the strict inequality on their common domain. Taking a [short-window limit](local_limit.md) with a new normalization requires a separate sign check.

The exclusion concerns using a history statistic **directly as the instantaneous rate**. An elapsed duration integrated along different worldlines need not obey the three-speed identity. An independent rule for matching events across preparations or transporting a regional change to the metric could also give a different answer. The compact [exterior comparison](compact_dial.md) tests why this distinction matters.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.boost_dial` from the repository root. For each adjacent Lean module, run `lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/BoostDial.lean` from `Lean/` with the corresponding filename.
