# Two outward pulses fit inside the compact source's empty annulus

**Inner's aim and Outer's clock separate a mass increment from a uniform change of vacuum curvature.** Two tagged pulses per preparation suffice in the ideal geometric comparison. The same two stations receive and emit on each trial. No mirror, synchronization between stations or measured value of their angular separation is needed.

[Source and calibration](../row_26/compact_current.md) · [Smaller round trip](../row_26/annular_light.md) · [Ray integral](contrast_exterior.md) · [Independent shooting checks](test_pulse_window.py)

## Which events fit?

Use the supplied unit de Sitter reference. Write r for flat radius, x=r/m for areal radius and τ=log(2m√(1−x²)). Both widths have b≤.0125. Over 1/4≤x≤1/2 and −.20≤τ≤.13,

    .01 < m−r = exp(τ−atanh x)/2 < .4875,
    .99 > m+r = exp(τ+atanh x)/2 > .5125.

The extrema occur at corners. Thus the compact wave vanishes throughout the box and the box lies inside |m−.5|+r<.49. Extending to τ=.20 at x=.5 would leave this preparation domain, even though the ideal pulse still vanishes there. The smaller .28 to .40 round trip fits the full symmetric ±.20 window.

Take Inner at u=1/4 and Outer at v=1/2, with fixed areal radii and fixed angular separation. Place Outer on the direct blank ray with launch sine s=1/2 to the outward radial direction. The blank flight takes

    ∫ᵤᵛ dx / [(1−x²)√(1−B²(1−x²)/x²)]
      = [atanh √((1+B²)x²−B²)]ᵤᵛ = .3125777713,    B²=1/60.

If τ increases send at −.195 and −.190. If it decreases send at .125 and .120. Both arrivals fit. These are blank scheduling coordinates. Inner keeps the proper separation .005√(1−u²) on its own clock. The source phase and endpoint preparation must be reproducible within the margins.

## What is held out?

Assume a common clock and light geometry with negligible probe and support stress. In a connected spherical vacuum the required input is a metric locally expressible through first order with radial factor F and lapse proportional to √F. A time-only factor in that lapse can be absorbed into the time coordinate. The moving source need not be static. Vanishing material at the stations alone would not give this relation.

Allow a uniform background drift as a control. With y=u/x, take

    F=1−h y−λ/y²,     h=2μ/u,    λ=Λu²/3,    (h₀,λ₀)=(0,1/16).

Inner records the sine s needed to reach Outer, by aiming on repeated matched trials if necessary. Outer records the incoming direction and the interval between identified arrivals. Let Z be this interval divided by Inner's emission interval, both on calibrated proper clocks. For direct outgoing null rays,

    Z²=F(v)/F(u),      sin θᵥ=Zs/2,
    Φ=∫₁⁄₂¹ s dy/√H,   H=1−s²y²−h(1−s²y³)−λ(1−s²).

Here Φ is fixed. Holding s fixed while changing the source would generally select another receiver. With δ a first variation at the blank, set p=−δ log s and z=δ log Z. Differentiation gives

    p=P δh+(2/5)δλ,       z=δh/5−(32/15)δλ,
    P=(1−⟨y³⟩/4)/(2·15/16)=.4673464501,

where the average uses weight (61/64−y²/4)⁻³ᐟ². Therefore

    p+3z/16=(P+3/80)δh.

Even a drift hiding the entire clock effect, δλ=3δh/32, leaves a steering change. The incident sine checks clock and angle consistency. The bend change δ(Φ+θᵥ−asin s) equals (1/√3−1/√19)p+z/√19.

With fixed Λ the independent [two-aperture inference](../row_26/annular_light.md#2a--which-comparisons-set-the-prediction) gives η δh=2E **if** fixed-volume balance and a constant exterior mass hold. Then η(p,z) is (13.2747, 5.68087) wide and (26.5493, 11.3617) narrow, per unit source setting. The scale-free prediction p/z=2.33673 differs in sign from −3/16 for pure curvature drift. Radii, relative clocks, radial directions and angular station keeping need independent calibration. Errors in p,z of at most e,f cost at most (e+3f/16)/(P+3/80) in inferred δh under the two-parameter model.

**Window control.** In the exact comparison metrics with |h|,|λ−λ₀|≤.0001, F changes by at most .0005, by .0002 at Inner. Comparing H/s² with its blank value at s=.499 and .501 brackets the required sine. The squared local sine scales by less than 1.005, so the flight stays below .314 and the coordinate gap below .00501 in the static normalization. This is a scheduling check, with no finite error allowance inferred for a physical metric. The source pulse, vacuum equation, clock calibration and independent strength still need to be linked in v4.

Run from the repository root with `.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.openwave.row_27.test_pulse_window`.
