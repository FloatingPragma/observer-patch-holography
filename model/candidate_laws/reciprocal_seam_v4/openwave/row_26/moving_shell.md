# A moving observer can determine the missing clock response

**One weighted comparison on a finite band predicts the mean inward acceleration of released probes.** Extending the comparison to nested regions in the same family determines the entire spherical response, including the bearing and clock predictions for light. The [two whole-boundary averages](paired_surveys.md) eliminate the separate radial survey. The source may move. This route needs neither an exterior Einstein equation nor a sign assumption on curvature. Its price is a physical survey of the same regions by resting and moving observers.

[Field derivation](moving_pulse.md) · [Geometry calculation](moving_shell.py) · [Numerical controls](moving_shell.json) · [Exact algebra and tests](test_moving_shell.py) · [Five finite implications in Lean](MovingShell.lean) · [Clock and light predictions](../row_27/pulse_window.md)

## The shortest test

1. D weighs the [compact pulse](compact_current.md) by velocity correlations, obtaining E. C and a passing observer M agree on a central event and compare two nested regions each, in their respective rest frames. Their velocities are calibrated independently. On matched copies the [regional entropy calculation](moving_pulse.md) predicts the moving difference to be γ times the resting one. The two shots use the same pulse, with no knowledge of its gravitational response.
2. Survey proper radial lengths on the resting sections and the difference of two fixed-volume area responses on M's section. A whole-boundary measurement is required. Form the single signed combination in (3). A proof that forces its value on the measured source is sufficient. A direct measurement of the final acceleration adds no premise to this inference.
3. Reserve probes and two identified light arrivals for predictions. A single band gives just an average. Extending the balances across apertures, epochs and small velocities gives a pointwise inverse square and a clock profile on their common domain. Any absolute prediction needs the independent area coefficient η and the same clocks, source, length and action units throughout.

**What the controls resolve.** In horizon units use b=sinh(rapidity)=.2, speed .196116, and one unit of geometric response. A rival with an extra 2/x in the clock response has exactly the same resting volume at every aperture. Put Dᵣ=−x²δa, positive for an inward change relative to the vacuum. These are calculations on comparison metrics.

| M's radii | Rest, either metric | Moving | Moving, rival | Inferred mean Dᵣ | Rival mean |
|---|---:|---:|---:|---:|---:|
| .20 to .24 | .119209 | .121570 | .118581 | 1 | −.901547 |
| .40 to .48 | .613395 | .625543 | .612546 | 1 | −.604949 |

For the wide pulse the target **η times** the moving difference is .431638 and 2.221015 respectively. Both values double for the narrow pulse. The table uses unit amplitude, independent of these targets. The [Level 202 relay](relay_entropy.md) already selects an entropy maximum on a different logical register. Its [six colour lengths](frame_average.md) remain fixed. Neither that maximum nor the field calculation establishes the physical area comparison.

## What is being compared?

Use the unit de Sitter reference, c=ℏ=1, and a smooth untrapped spherical band admitting diagonal areal coordinates in a neighbourhood of all sampled marks,

    ds² = −N(t,x)² dt² + dx²/F(t,x) + x² dΩ²,     N₀²=F₀=Q=1−x².
    p = δ log √F,    n = δ log N,    Dᵣ = x²(Q ∂ₓn − 2x p).

Here δ denotes a derivative at zero source setting. The radial geodesic equation for release at rest gives a=d²x/dτ_probe²=−F ∂ₓ log N initially, including when F depends on time. Thus Dᵣ is the scaled change specified above. Radius is measured by circumference. The reference t labels comparisons with C's clock at the centre. Arbitrary time relabelling in the first variation drops out.

For each reference radius r set q=√(1−r²). M has its own rest section through the common event at C's time τ. For each section define

    V_b(r) = δVolume − r δArea/(2q) = −r δArea|fixed volume/(2q),
    W_b(r) = r δS_matter/(2q),       Z_b = W_b − η V_b.

Use the same physical regions for both readings. The [first variation](cap_curvature.md) cancels arbitrary rim displacement because the reference has mean curvature 2q/r. A first-order displacement normal to the section has zero interior volume variation because the section is totally geodesic. Adjusting the volume must be admissible, and the matter slope and subtraction must transfer to the adjusted regions. An attained maximum of total entropy on a two-sided variation would force Z_b=0 by [stationarity](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40-L53). Only differences enter here.

Write Δ for outer minus inner at u,v. The independently derived pulse slope gives

    ΔW_b = πγ E Δ(1/q),      γ=√(1+b²).                                   (1)

A stationary survey of very thin shells at fixed areal ends reads ∂ᵣV₀=−4πr²p(τ,r)/q. This measures p only. The lapse is exactly the missing information.

## A finite velocity supplies the other measurement

For w the cosine of the polar angle in M's rest frame, the same reference mark in the resting chart has

    s=√(1+b²w²),    x=rs,    t=τ+atanh(brw/q).

Indeed the unit hyperboloid coordinates relative to the central event are X⁰=brw, X¹=γrw, |X⊥|=r√(1−w²), X⁴=q. The intrinsic metric is dr²/q²+r²dΩ². Write K[f] for the positive integral over u≤r≤v, −1≤w≤1,

    K[f] = ∫∫ π b² r (1−w²)/(q s³ Q) f(t,x) dw dr,    k=K[1].

For b≠0 and vγ<1, k>0. Let P[p] be the moving difference ΔV_b computed from the surveyed radial lengths alone, setting the lapse perturbation to zero in the integral. Then

    C[p] = P[p] + K[2x³p],       ΔV_b = C[p] + K[Dᵣ].                       (2)

**Proof.** Pull back −2Qn dt²−2p dx²/Q. Each measure changes by half its tangential trace. With B=b² and h=B²w²(1−w²)/s² the radial term is

    P[p]/π = −∫∫ 2r²(q²s²+h)p/(qQ) dw dr + Δ∫ r³ h p/(qQ) dw.

For the lapse part of ΔV_b/π the interior integrand is L n and the rim is A n, where

    L = −2r² B [w²+(1−w²)q²]/(qQ),       A = r³ B q(1−w²)/Q.

Put j=tᵣ/t_w=w/(r q²). The identity L+∂ᵣA−∂_w(Aj)=0 permits integration by parts, since Aj vanishes at both poles. The remaining term is A(∂ᵣ−j∂_w)n. This derivative is at fixed t and acts on x with coefficient Q/(q²s). Thus the lapse contribution is K[x² Q ∂ₓn]. This proves (2) even when n and p vary with both arguments. The tests include an independent pullback with time-dependent functions and a change of clock label.

## What would close the implication?

Let μ=E/(4η) be a **prediction**. Use p★=n★=−μ/(xQ) as a comparison variation on the band only. For this pair Dᵣ=μ. Direct integration of (2) gives ΔV_b★=4πγμ Δ(1/q). The following short verification avoids a singular point at the centre. Differentiate at the outer rim, put z=w/s and divide the angular density by πμr/q³. It becomes

    2(1+B) + d/dz [−B z (Bz²+r⁴−1) ((1+B)z²−1)/(Bz²+r²−1)²].

The bracket vanishes at both limits ±1/γ. The [symbolic check](test_moving_shell.py) starts from the radial integral and lapse term in (2). Thus (1) equals ηΔV_b★. Subtracting this reference yields

    η k (K[Dᵣ]/k − μ) = Z_b(u) − Z_b(v) − η C[p−p★].                       (3)

**One finite test.** The single scalar on the right must vanish for this mean prediction. This is a weighted test on independently made surveys. It requires no differentiation in observer speed. The radial term C samples length responses across the band and on its rims. It cannot be inferred from two resting areas alone. Independent errors ε on ΔV_b and e on C give error at most (ε+e)/k on the inferred mean before source, gain and chart uncertainties. The two gains 1/k are 636.37 and 123.48. Near zero velocity the error cost grows like 1/b². A finite test of two averages cannot prove a pointwise law.

**Pointwise implication.** Suppose instead the weighted balances have equal residuals across the nested radii, separately for each observer and event. The common residual can vary with velocity and epoch. Apply this to resting observers throughout the band. Differentiating (1) and the resting shell volume gives p=p★. Then (3) makes every moving mean equal μ. Shrink the radial interval to any interior radius and take nonzero b to zero. The support of the positive normalized average shrinks to that mark in time and radius. Continuity gives Dᵣ=μ everywhere, with no derivative in speed and no constraint on the sign of a curvature component. This last inference uses a family of balances or a theorem covering the family. It cannot use fixed nonzero measurement errors in the shrinking limit.

Now ∂ₓn=∂ₓp★. The time-only offset in n is removable. Consequently the response has

    δF = −2μ/x,      δa = −μ/x²,      N² = F through first order in a rescaled t.

This gives four times the inward correction at half the radius. The [two light arrivals](../row_27/pulse_window.md) then have the same metric, giving η times the steering and clock changes (13.2747, 5.68087) on the wide source. The narrow prediction doubles both. The extra clock term in the rival changes Dᵣ to μ(1−2Q). It reverses the sign on both bands while preserving all resting surveys. Time-dependent changes of clock label leave (2) unchanged.

## Domain and outstanding experiment

The two finite controls at τ=0 fit inside the [pulse domain](moving_pulse.md). Every mark has .20≤x<.49 and |t|<.11. The resting diamonds throughout that rectangle enclose the launch with a collar inside the preparation diamond. For the optical prediction use the separate, narrower velocity range |b|≤.005 on .25≤r≤.50 and −.20≤τ≤.13, with the open margin proved there. The pointwise argument at the endpoints uses that margin. The finite two-band controls alone give no optical prediction.

The strategy follows [fixed-volume entanglement equilibrium](https://arxiv.org/abs/1505.04753) and [causal diamonds in de Sitter space](https://arxiv.org/abs/1812.01596). The use of several frames resembles [the holographic CFT argument](https://arxiv.org/abs/1312.7856). Here (2) uses measured regions in a proposed geometry. No AdS duality, entropy bound by itself or ordering of events supplies (3).

**Open on v4.** Establish that the observers' accessible registers, clocks, admissible volume variations, whole rims and independently weighed stress have the stated common physical interpretation. Test the residual on that construction and derive [the absolute gain](shell_scale.md) without fitting a force. Transferring the result to matter, to null signals or beyond this first variation requires the corresponding response and probe identifications. A prescribed de Sitter blank fixes no such change. There is no new gravitational mass in the catalogue from this calculation.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.moving_shell"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_moving_shell" "$m.test_moving_pulse"
~~~
