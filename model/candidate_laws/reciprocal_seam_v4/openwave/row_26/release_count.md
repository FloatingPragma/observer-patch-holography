# A short test of the Newton limit with two signals

**Two stationary observers can predict mean free fall without tracking a falling body or assuming an exterior field equation.** They need the change in their pulse spacing ratio and one weighted count of shared events between the pulses. A separate earlier signal gives the source energy in the prepared scalar theory. The missing result is the change in the geometric readings on that same preparation.

[Calculation](release_count.py) · [Forecasts and controls](release_count.json) · [Numerical checks](test_release_count.py) · [Five finite identities in Lean](ReleaseCount.lean) · [Earlier pulse](incoming.md)

## The comparison

Use the reference horizon as the unit, c=ℏ=1, q(x)=√(1−x²). Inner at areal radius u sends two spherical fronts. Outer at v records their arrivals. Each has a calibrated clock. The relays in between identify events between the same two fronts, one record per agreed event. They weight each by u/x for its surveyed radius x, or retain it with that probability. Use the expected weighted count C. Determine x independently of incoming signal strength. Correct for sampling and missed events independently.

On repeated trials with and without the source, measure slopes in its squared amplitude at zero,

    z = δ log(Δsᵥ/Δsᵤ),       k = δ log(C/Δsᵤ).

Δs is the interval on each observer's clock. The first measurement needs no shared zero. The second needs a stable unit at Inner. A [field comparison](interval_gain.md) tests timing independently if the test field follows the same geometry. The [guide trials](shell_events.md) show how a probability of detection can change at unchanged spacing.

Take initial areal acceleration a=d²x/ds_probe² of a radial geodesic released from rest, using the probe's proper time. Subtract reference expansion. Average **uniformly in areal radius** over [u,v]. Then the predicted mean inward change per unit drive is

    Aᵤᵥ = −∫ᵤᵛ δa dx/(v−u) = [(1−v²) z + (v²−u²) k]/(v−u).          (1)

The result assumes one stationary spherical geometry during this comparison, proper clocks, a fixed angular coverage and marker density per unit proper four-volume, and independent identification of areal radii, stationary support and geodesic release. An agreed causal order alone does not calibrate density or distance. No position or time of a fallen probe enters the right hand side.

## Proof

Use a diagonal static chart on the common annulus with metric −N²dT²+dx²/F+x²dΩ². T labels the same translation used by the signal pairs. Its normalization drops out. At the reference N=q, F=q². Write n=δ log N, p=δ log √F. The two fronts differ everywhere by the same coordinate interval by stationarity. Hence z=n(v)−n(u). Integrating the four-volume between them with the weight above gives

    C/Δsᵤ = 4πρu ∫ᵤᵛ x N/√F dx / N(u),
    (v²−u²)[k+n(u)] = 2 ∫ᵤᵛ x(n−p) dx.

Here ρ includes any constant coverage fraction. The radial geodesic equation at release gives a=−F ∂ₓ log N and δa=2xp−q²n′, where the prime denotes radial differentiation. Integration by parts gives

    −∫ᵤᵛ δa dx = [q² n]ᵤᵛ + 2∫ᵤᵛ x(n−p)dx.

Eliminating the integral proves (1). This works for arbitrary smooth first variations of N and F. The [Lean checks](ReleaseCount.lean) cover the elimination, two calibration changes and the band and strength algebra. The geometric derivation and the application to a physical clock and count are separate.

## Which single equality would close the averaged prediction?

For each band and preparation, obtain E from D's [velocity correlations](compact_current.md) or independently recover it from the [incoming records](incoming.md). The [two-entropy comparison](shell_readout.md) gives the same E in this field. With a separately established area entropy coefficient η and the OPH identification G=1/(4η), require

    4η u v Aᵤᵥ = E.                                                   (2)

Equation (2) is a **target to test**. Substituting the predicted z and k into (1) checks the mathematics only. The direct theorem-led route measures or derives z and k independently and checks (2). The [entropy route](shell_readout.md) can instead imply it from the paired balance and vacuum constraints. The [boundary calibration](shell_scale.md) explains why the entropy assigned to the physical surface requires independent evidence. A supplied de Sitter radius alone cannot set G.

If (2) holds for every subinterval of an open annulus, continuity gives −δa=E/(4ηx²) pointwise by differentiation. A finite pair gives the corresponding two averages only. For example, take n=p supported strictly between 1/4 and 3/8 and zero at the rims. This leaves every reported z and k unchanged but adds (q²n)′ to the local inward change. A [different control](cap_control.md) preserves three regional balances. Neither the averaged result nor this spherical calibration asserts the tensor law for arbitrary matter.

## Double both radii

Use the earlier [incoming arm](incoming.md), then the interval −.15≤T≤.13 in the reference static convention. For 1/5≤x≤1/2 the null coordinates .5 exp(T±atanh x) stay in (.01,.99), straddling [.4875,.5125]. The scalar profile vanishes there. This establishes the support window, without assuming a stationary response of the geometry. Send at −.080 and −.075 on each independent trial. Both blank flights take less than .126. Strict margins persist for sufficiently small smooth changes. The full 1/4 to 1/2 control uses the [longer window](../row_27/pulse_window.md) and an earlier launch.

| Band | η A for the wide pulse | η A for the narrow pulse | η A for the coherent difference |
|---|---:|---:|---:|
| 1/5 to 1/4 | 71.01083 | 142.02166 | 103.74442 |
| 2/5 to 1/2 | 17.75271 | 35.50542 | 25.93610 |

These are predictions. An inverse square gives exactly a factor of four for these two band means because the mean of x⁻² is 1/(uv). One can test the ratio before knowing the strength, provided the response is distinguishable from zero. To generate separate z and k forecasts the calculation also evaluates N²=F=q²−2tμ/x with μ=E/(4η). This additional choice is unnecessary for (1).

## What can fool the comparison?

* **Incoming power alone.** Holding the reference clocks and event measure fixed gives z=k=0 and **zero inferred change** even with the full source signal. The fixed-background scalar construction allows this control.
* **An interior change invisible to both end clocks.** On [1/4,1/2] set b=64(x−1/4)(1/2−x). The choices (n,p)=(b,0) and (0,b) both give z=0. Their k values are +2/3 and −2/3. The inward means are +1/2 and −1/2. The count distinguishes them. Conversely n=p=x−u changes the clock ratio at fixed count rate.
* **Errors.** With fixed radii the absolute error is at most q(v)² ε_z/(v−u)+(u+v) ε_k. A uniform fractional density slope d alone adds (u+v)d. Duty, clock drift, event duplication, changing apertures and finite-drive errors require separate bounds. The [tests](test_release_count.py) compare nonlinear arms to the first variation. Accuracy on synthetic profiles gives no sensitivity guarantee on recorded events.

[One light path](angular_release.md) can replace the clock and count measurements if independently surveyed throughout the band. A [single signed curvature comparison](one_ricci.md) can promote the two exact means to a pointwise result in the stated symmetry class.

**Standing.** OW-26 stays Open. The prepared CFT supplies a source and the calculation shortens the geometric comparison. The registered process has yet to supply an independently calibrated response in the same geometry, identify free probes and fix the strength without fitting the pull. OW-27 also needs the [bearing comparison](../row_27/pulse_window.md).

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.release_count` and the linked tests from the repository root.
