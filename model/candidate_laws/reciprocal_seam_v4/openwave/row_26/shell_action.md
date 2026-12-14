# What would the same pulse do to a shell, a clock and a light bearing?

**One combination of the regional entropy slopes tracks the conserved score even while the pulse moves.** In a proposed spherical reconstruction it gives a mass change without specifying the profile inside the inner surface. Equal first-contact work at 291 and 290 would need different conversions on the same clock. The end conversion alone would leave less than .057 tick of flight in a five-count echo.

[Replay](shell_action.py) · [Rates and conditional coefficients](shell_action.json) · [Controls](test_shell_action.py) · [Lean algebra](ShellAction.lean) · [Physical premises](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293)

## 2a · Two ways to measure the change

Use the [mechanical pulse trial](mechanical.md) on the registered five holders 291–290–481–483–480, with the same common reference, exterior and continuing counts. This is a follow-up simulation on Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The third arm at 483 stays parked. On separate launches pulse 291, 290 or 480. Mix the pulsed preparation into idle with no retained mixture label. Take derivatives at zero admixture. Distinguish the first-contact action gain W in radians from the change δQ of the conserved exchange score read by undisturbed repeats.

Let H₂ and H₃ denote the conditional entropies of the two larger [regional instruments](regional.md). From the ticket arrays 3T₃−2T₂ = 30 at **every** site. Therefore for s ≈ .55007253,

    C = 3 δH₃ − 2 δH₂ = (3s/19) δQ.

The identity uses no geometry. It works at every undisturbed A origin, since the reference is sweep-stationary and Q is conserved. Taking a classical average over the origin preserves C at first order. A sweep-stationary version can be obtained in the limit of uniform sampling of the first N origins, since shifting that sample by one removes and adds just one term. This averaging is a choice of preparation. It does not prove a static spacetime.

The [replay](shell_action.json) takes the two entropy slopes directly from the full channel frequencies through five sweep origins, then compares with the repeats. The individual slopes change. Their combination stays fixed.

| Pulse | W | δQ | C in nats | Required L/τ below |
|---|---:|---:|---:|---:|
| 480 | .01151747 | .02932899 | .00254733 | .014080 |
| 291 | .01151747 | .02932899 | .00254733 | .014080 |
| 290 | .01151747 | .04777153 | .00414913 | .022934 |

The [matched redistribution](regional.md#a-prediction-for-an-independent-fixed-volume-survey) changes all three entropy slopes but gives C = 0 exactly. The uniform comparison gives C ≈ .09463663. In particular an interior change need not produce a change in the exterior mass inferred by this test.

## 2b · Eliminate the unknown interior

Use c = ℏ = 1. Assume the two registers correspond to concentric balls, with fixed proper volumes having equivalent radii 2L and 3L and a common flat reference. Assume G4 in the form η δAᵢ = −δHᵢ, with η independently calibrated and positive. These identifications still need evidence. Require a regular spherical spatial geometry in area radius r with radial element dr/√(1−2m(r)/r). This defines m from the spatial geometry. It does not yet relate it to material energy.

At fixed volume a boundary at reference radius R shifts by δR. Differentiate the radial volume integral at m = 0.

    R² δR = −∫₀ᴿ r δm(r) dr,
    R δH = −8πη R² δR = 8πη ∫₀ᴿ r δm(r) dr.

Subtract the two relations. No assumption on the interior profile is needed. With x = r/L, the following is an average over the intervening shell.

    μ = (2/5) ∫₂³ x δm(xL)/L dx = C/(20πη L²).

If δm is constant there, it equals L μ. Any material precisely at the inner boundary contributes on its exterior side. With absolute errors e₂ and e₃ in the two entropy assignments allow (2e₂+3e₃)/(20πη L²) on μ. [Lean](ShellAction.lean) verifies the elimination and error arithmetic under the stated equations. The [numerical control](test_shell_action.py) solves for the changed boundaries of two different finite cores with the same exterior. Keeping the radii fixed instead would miss the volume constraint.

## What the late observers should see

Now additionally assume a static spherical spacetime with flat reference, one time and light geometry, and a stationary scalar response for these interventions. This requires evidence even on a sweep-stationary release. Spherical averaging of directed pulses is also a physical assumption. Require constant shell mass change and the [vacuum lapse response](../row_27/exterior.md#what-two-directions-give) ∂ₓ δ log N = μ/x². These are separate premises about the exterior.

* **OW-26.** A station at x compares ranges to a probe released from rest on its own clock. The outward-positive acceleration changes by −μ/(L x²). Positive C predicts extra inward attraction.
* **OW-27.** Inner at 2L emits a tagged pair and Outer at 3L compares the proper spacing to the recorded emission spacing. The ratio changes by μ/6. With launch sine 1/2 the bend changes by 2μ(√(8/9)−√(3/4)) radians. Use the swept angle plus arrival bearing minus launch bearing. Both observers are static within each trial.

The spacing derivative integrates the lapse gradient. For the [full bend](../row_27/exterior.md#why-a-local-bearing-alone-misses-part-of-the-effect), the reference ray has local sine 1/x. The first variation is the integral from 2 to 3 of

    [δm(xL)/L + x² ∂ₓ δ log N] / [x³ √(1−1/x²)].

Endpoint shifts drop out because the reference bend vanishes for every endpoint pair. If the two numerator terms differ from μ by at most a and b uniformly, respectively, the bend error is below .076784(a+b) and the spacing error is at most b/6. The acceleration error is at most b/(L x²). These are derivative bounds. Finite changes require remainder estimates.

For the 480 pulse the products of ηL² with μ, spacing change and bend change are .000040542, .000006757 and .000006226 respectively. These predictions have a common scale still to be measured. Holding the spatial metric response fixed and freezing the lapse instead removes the acceleration and spacing responses and halves the bend. This control shows why the spatial source alone does not close either row.

## A calibration we can test already

The [pressure correction](stress_balance.md) accounts for the difference between contact response and conserved score. A [common strength test](stress_scale.md) then addresses the absolute scale. A [radial survey](../row_27/clock_bearing.md) could replace the vacuum lapse hypothesis for an oblique ray.

Could Q itself supply the missing clock? A [two-observer comparison](score_clock.md) excludes every single conversion from Q to the generator of a sweep, even allowing arbitrary additional turns. The ordered local action still predicts the clock readings.

Suppose the entire added active mass is the first-contact gain W divided by a common proper tick duration τ, with no further work, stress, losses or controller terms. Then μ = G W/(τ L), with [G = 1/(4η)](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1208). Combining gives

    L/τ = C/(5πW) = 3s δQ/(95πW).

The common coupling cancels. At the waiting end δQ = 8W/π, so τ/L = 95π²/(24s) ≈ 71.02188. With .000001 absolute error per repeat, the respective errors on δQ and W are at most 104 and 8π times that allowance. Including receipt rounding and .5500 < s < .5501 gives L/τ in (.0139,.0142) at the ends and (.0227,.0231) at 290. The intervals are disjoint. Even a common multiplier of all the entropy slopes or action gains cannot reconcile the two addresses. Changing the register at one location would require its own independent calibration.

**Does averaging all active costs help?** Test this separately on the matched redistribution. Its measured outer and inner odd rates change by −.0137310 and +.0308947. At either sweep phase [stationarity](live_source.md) gives the same two numbers in active outer and inner order. This leaves 9 δx + 4 δy = 0 by the mixture construction, yet (π/2)(δx+δy) = +.02696074 radians **at every visit**. An error of .000001 on each repeat in both arms costs at most .000026 radians on this comparison with the mixture fixed. The active cost has the same mean at consecutive counts on each arm, so the mean change at a switch vanishes too. Any normalized average over time of these total active means still changes. With the shell premises this rules out identifying that average alone with the exterior mass through any common positive linear conversion. Keeping the spatial contribution of the [outer bond](exposure.md) restores the score. The physical reason for such weighting remains to be derived.

**Echo control.** For the end assignment alone, give the two links 481–483–480 length L each in the common flat reference. The [five-count echo](live_echo.md) then has less than .0568 tick of flight if these are reciprocal direct light legs. If first physical return is in (4,5] ticks, all other delays together must exceed 3.9432 ticks. This rules out a two-tick cap under that reading. A scheduled detector may miss an earlier physical return. The recorded appointments alone do not give that cap or a light-speed ruler.

The experiment therefore excludes one simple work conversion under the joint spatial assumptions. It leaves open the physical region, switching and controller work, the actual clock calibration and the gravitational coupling. No measured pull or bending is reported.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.shell_action"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_shell_action"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/ShellAction.lean)
~~~
