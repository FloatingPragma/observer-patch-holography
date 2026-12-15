# One compact pulse on a family of moving caps

**C can predict a difference of regional entropy slopes from D's independent release energy.** For concentric caps at the same central event with the same boost, the pulse's second moment and the clock epoch cancel. The difference is larger by the Lorentz factor γ than in the resting frame. The prediction uses the supplied effective scalar and the vacuum geometry. It uses no area balance or gravitational equation.

[Pulse preparation](compact_current.md) · [Two-sided path](pulse_curve.md) · [Calculation](moving_pulse.py) · [Receipt](moving_pulse.json) · [Checks](test_moving_pulse.py) · [Geometric comparison](moving_shell.md)

## 2a · C's entropy and D's velocity readings

Keep one softened path for each width σ=1/80 or 1/160 on D₀ given by |m−m★|+|x|<.49, m★=1/2. The effective scalar is ψ in flat coordinates and Φ=mψ on the unit de Sitter reference, with c=ℏ=1. D compares the excess velocity covariance on the release plane. In the limit per unit dial it gives g² at coincidence after vacuum subtraction, with g the [radial bump](compact_current.md#2a--one-preparation-two-readouts). The limiting displacement has zero value there. Its improved stress has zero flux and density g²/2. Denote the integral of this density by M and its second spatial moment by I. Write E=m★M for the central static energy.

C compares the regional vacuum-subtracted entropy slope Y_b on nested caps. Use the [coherent cost convention](current_ball.md#two-independent-routes-to-the-derivative) including its scalar rim term. This requires the full regional field access and the preparation of [the thermal curve](thermal_curve.md). A moving observer's central number record alone has no demonstrated sufficiency here. The measured guide contact tests one input kernel. The regional predictions below are calculations in the supplied field limit.

## Moving regions and the release integral

Use increasing m, central m_c=m★ exp(τ), fixed orthonormal time direction (γ,b,0,0) at the centre with γ=√(1+b²). For areal radius r put q=√(1−r²), d=1−γ²r². Following the [central geodesic](tilted_cap.md#2b--same-diamond-two-ways-to-integrate) through signed proper times ±atanh r gives the flat tips

    m± = m_c q/(1∓γr),     x₁± = ±m_c b r/(1∓γr).

The flat midpoint, unit normal and radius are

    C₀ = (m_c q/d, m_c bγr²/d),    N=(γq,b)/√d,    R=m_c r/√d.

Transverse components vanish. Take flat signature −+++, y=X−C₀, T=−N·y. The diamond vector ξ=[(R²−y·y)N−2Ty]/(2R) on its central plane equals the resting normal times (R²−|y|²)/(2R). Its contraction with the conserved traceless stress gives a conserved current. The compact initial support lies strictly inside every diamond below. In the flat rest frame, every initial point obeys |T|+|y_spatial|<R. Its signals up to the waist remain inside, in either time direction. Thus the field vanishes near the rim, and the same flux can be integrated on the release plane. Equivalently extend the smooth compact solution, integrate on both entire planes, and use finite speed to discard the portions outside the diamond.

At m=m★ direct expansion gives

    r ξ⁰/q = γ[m★/q − (m_c²+m★²+|x|²)/(2m_c)]
              + b(m★−m_c q)x₁/(m_c q).

Integrate against 2π times the release density. The last term vanishes for a centred radial preparation. Hence

    W_b(r) = r Y_b/(2q) = πγ [ E/q − ((m_c²+m★²)M+I)/(2m_c) ],
    W_b(v)−W_b(u) = πγ E [1/q(v)−1/q(u)].

These are predictions at fixed reference caps. Errors εᵤ, εᵥ on Y cost at most [u εᵤ/q(u)+v εᵥ/q(v)]/2 on the difference with exact frame and radius calibration.

## A common domain with room to move

The first box is .20≤r≤.50, τ=0 and |b|≤.20. The second is .25≤r≤.50, −.20≤τ≤.13 and |b|≤.005. Enlarge **each** bound outward by .0001. The four strict clearances below apply on the enlarged boxes.

| Box | m₋−‖x₋‖−.01 | .99−m₊−‖x₊‖ | .4875−m₋−‖x₋‖ | m₊−‖x₊‖−.5125 |
|---|---:|---:|---:|---:|
| First | >.243 | >.0041 | >.063 | >.077 |
| Second | >.225 | >.00059 | >.045 | >.015 |

The first two put both tips and the entire diamond inside D₀. The last two enclose the larger launch. For B=|b| the endpoints are m_c(q±Br)/(1∓γr) for the outer extrema, with opposite numerator signs for the inner extrema. Both future bounds increase with r and both past bounds decrease, since (γ−r)²−B²q²=(1−γr)²>0. At fixed r increasing B enlarges the outer span and shrinks the inner one, using γ>r+Bq. All endpoints increase with τ. The tests enclose the corner evaluations by interval arithmetic. At r=.50, τ=.13, b=.01 the preparation already fails the upper-tip check.

**Transferring the same derivative.** The [restriction bound](thermal_curve.md#one-preparation-for-all-three-observers) contracts the common displacement error ε on D₀ to each smaller diamond, irrespective of orientation. As in [the resting comparison](pulse_curve.md), K<118, and the entropy quotient differs from the coherent prediction by at most 22ε+27848|t|^(1/3) for 0<|t|≤25⁻³. Here ε→0 from either side without a numerical rate. Never retune the softened displacement in a moving frame.

For the [separate stress and rim estimate](thermal_stress.md#why-the-rim-is-controlled) enlarge the flat radius to L=R+.0004. The two extreme delays change by at most .0004(N⁰+|N¹|)<.00052. The enlarged regions still fit. With .08<R<.34 the rim term is bounded by

    max(4L, 2LR²/(L²−R²)) ε²/(3R) < 300 ε².

Thus the same limiting integrated source works throughout. The sharp support statement concerns the tangent. Finite softened preparations may have nonzero tails. The estimate makes no claim of pointwise stress convergence.

## Independent propagation and controls

The calculation propagates the [two endpoints of the pulse primitive](compact_current.py) to the flat waist m=C₀⁰+(N¹/N⁰)(x₁−C₀¹). The proper flat measure there is d³x/N⁰. Integrate π times the sum of (R²−|y|²)/(2R) times the squared time and space derivatives in the rest frame, and ψ²/R. Splitting radial integrals at the compact primitive endpoints resolves both widths. Using 104 and 144 radial nodes gives the same results as the release stress calculation and prediction within 10⁻¹⁰ on the listed cases. This is a numerical consistency check.

At r=.50, τ=0 and b=±.20 the centred wide and narrow slopes are 24.371128 and 48.761449. Displace the wide launch by .01 in the positive first direction as a separate control. The odd term survives and I increases by .01² M. The corresponding slopes are **24.243962** at b=−.20 and **24.435246** at b=+.20. A tilt sign error passes the centred check but fails this control.

**2b · Scope.** This supplies the source side on a common reference. Physical access to those tilted caps, the transfer to moving volume-matched boundaries and an independently established stationary generalized entropy remain distinct premises. No metric response or attraction enters the calculation.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.moving_pulse"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_moving_pulse"
~~~
