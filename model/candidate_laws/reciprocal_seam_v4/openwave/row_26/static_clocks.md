# What would stationary observers on both balls measure?

**A single reference repeat fixes the proposed flat radius at .55734 ticks, independently of the area offset.** On the five-holder schedule this would require more than 3.065 ticks of extra time on at least one pair of replies. A stable schedule with this much waiting exists. In contrast, a calibrated light return on a tilted path could distinguish two area calibrations on one clock.

[Calculation](static_clocks.py) · [Record](static_clocks.json) · [Tests](test_static_clocks.py) · [Moving alternative](../row_28/moving_balls.md)

## 2a · Two readings on separate copies

Use 291–290–481–483–480 on [Level 4](shared_relays.md), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The archive supplies the four bridges. These are simulated follow-ups with supplied alignment and preparations.

1. The [first repeat at 290](live_source.md) on undisturbed copies reads r₀=.69403099 on the reference. The odd probability is p₀=3−4r₀. It increases by Δp on changing to the uniform comparison. The same holds at 483.
2. On the flat candidate, the [continuing relay](continuing_relay.md) registers six replies five records after launch, with the eight direct probes in the gaps. Each direction first distinguishes the neighbouring setting after one record. These are probability contrasts across trials, with earlier measurements retained. The registered appointments supply no physical arrival fraction.

## 2b · Test two centres in one static spacetime

Use the [overlapping balls](overlapping_balls.md#2b--test-the-interpretation-in-a-shared-spacetime), with 481 and 290 strictly inside one another's regions, equal fixed proper volumes, shared stationary observers and the **full** static spherical Einstein relations with no other background. Use just the [entropy slope](volume_control.md) to calibrate the area response at the reference. Extending the reciprocal indicator itself to finite strength already fails on these balls.

The density is constant by the shell argument in that comparison. The lapse N must also be radial about both centres in a common static slicing. Distinct stationary time normalizations differ only by constants. On each shell an open patch meets the other region off the line of centres. The same lapse gradient parallel to both radial directions must vanish there, hence everywhere by radiality. Thus all stationary clocks agree in calibrated proper units. A geodesic released at rest remains at rest in this region.

The spatial metric has constant sectional curvature K/R★² with flat reference radius R★. With constant lapse the orthonormal Einstein components are 3K/R★² in time and −K/R★² in every spatial direction. Thus **pressure = −ρ/3**. The even mean of two density readings at four-velocities (5/3, ±4/3, 0, 0) must be 59ρ/27. Pressureless matter would give 25ρ/9. A positive density cannot join directly to static vacuum without an additional layer because radial pressure would have to vanish. These are interior predictions for a proposed stress reader. The colour repeats alone measure no pressure or external pull.

### How large must the flat ball be?

Write P★=η4πR★², L=R★/τ, where τ is one proper tick and c=ℏ=1. For mixture fraction t use the [regional excess](volume_control.md), Eτ=πtΔp/2, including all support. Assume G=1/(4η). Then

    K = 2GE/R★ = π²L tΔp/P★.
    s = log[(1−p₀)/(2p₀)],     K = 5(2s tΔp)/P★.

The second equality uses the fixed-volume entropy slope at zero and linear K throughout. Thus **L = 10s/π²**. The calibration requires Δp nonzero. An error of .0001 on the reference repeat gives .547 < s < .553 and .554 < L < .561. The test brackets the logarithm by bounding the exponential series. In particular no fixed additive area zero can buy a longer flight. An unmeasured energy conversion factor or an omitted source contribution could change this conclusion.

### Can the six replies tolerate that short a radius?

Apply the same flat radius to all three triples, using 481 also as centre for 480. Require stationary equal-duration ticks through all interventions, reciprocal travel with no shortcut, [forwarding after receipt](both_replies.md#2b--bound-a-delay-without-synchronizing-clock-origins) and physical arrivals in (4,5]. Measure excess over 2L before final rounding, including the scheduled one-visit wait. Denote the four flat leg distances in ticks by d₁ through d₄. The middle two add to at least L.

For each launch the first relay boundary is P ticks after emission. The last relay transmission is at least three ticks later, so arrival time is at least 3+P+d on that same leg. On each shared leg, the two opposite intervals P sum to two, cancelling the clock origins. The four launches on those legs therefore cost at least 16+2(d₂+d₃). The two outside launches together cost more than eight. The mean excess over all six exceeds

    (24+2L)/6 − 2L = 4 − 5L/3 > 3.065.

At least one triple has a mean above that bound. The timing inequality is sharp. Set d=L/2 on every leg and choose the four consecutive differences in clock origins to be (−3,−1,1,3)(d−ε)/3 with 0<ε≤d. Starting at each transmitting boundary, sample at the first tick on or after arrival. Every direct probe fits and all six return in bin five. Each triple has mean excess 4−5L/3+ε/3. At ε=d the origins agree and the waits are longer. Thus identical recorded bins allow different physical waits.

## A held comparison on one clock

For full strength use the uniform-curvature [area prediction](volume_control.md), including its nonlinear response. Compare zero area offset to one Planck time per tick, G/τ²=1. The contrast slope is .147<a<.154. With P=2s(1+3p₀)/3 and β=P/P★ the respective prescriptions give β=1 and β=P/(πL²) in (.61,.64). Both have K=5βa. Write θ for the proper radial angle on the spatial sphere. Its fixed volume requires

    2θ − sin(2θ) = 4 K^(3/2)/3,     0<θ<π/2.

Let 291 on the rim launch an identified light pulse with inward radial cosine c in [.785,.795]. Require an independently identified transparent ball and a rim array returning the signal along its reverse path. Measure the elapsed time T on 291's clock in ticks. Observer 481 separately compares the bearings of emission and reflection, separated by angle Φ. This is a **proposed** optical comparison, distinct from a programmed tag or a measurement of local force.

    T = 4L atan(c tan θ)/√K,      Φ = 2 atan[c/(√(1−c²) cos θ)].

For the derivation restrict to a great two-sphere, starting at (cos θ,sin θ,0) with unit tangent (c sin θ,−c cos θ,√(1−c²)). At travelled angle σ the ray position is start times cos σ plus tangent times sin σ. Its first coordinate returns to cos θ at σ=2 atan(c tan θ). The other coordinates give the bearing separation. The test independently solves for that intersection.

| Calibration | Nominal echo in ticks | Bounded echo | Bounded Φ in radians |
|---|---:|---:|---:|
| Zero offset | 2.05957 | >2.028 | >2.233 |
| Planck tick | 1.93767 | <1.972 | <2.108 |

Both readings increase with c and K. Indeed θ/√K increases because sin u/u decreases in the radial volume integral after scaling u by θ. Also atan(c tan θ) is convex in θ from zero. The rational check uses θ>.905 at K=.735 and θ<.728 at K=.4928, with alternating sine and cosine bounds. A launch at a tick boundary with total timing error below .028 tick, including reflection and detection, separates arrival after two ticks from arrival by two ticks. Alternatively a bearing error below .06 rad suffices at a threshold of 2.17. The present release supplies neither the surveyed reflector nor that optical calibration. No measured absolute coupling, delay or bent bearing follows yet.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.static_clocks"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_static_clocks"
~~~
