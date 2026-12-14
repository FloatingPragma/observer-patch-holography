# How much of a local pulse enters the conserved reading?

**At the end of the path on a stationary input, one contact fixes the gain.** A signed colour signal predicts the change of the active generator and the increase in the conserved exchange score. On a moving input the score also responds to the current entering during the preceding wait. Two launches give exactly the same positive contact work and opposite changes of the conserved score. The current predicts the difference.

[Experiment](mechanical.py) · [Frequencies](mechanical.json) · [Checks](test_mechanical.py) · [Local scores and current](source_transport.md) · [Conditional registers](regional.md)

## 2a · Send one impulse, read the neighbouring colour

Use the simulated [Level 4 trial](shared_relays.md) on 291–290–481–483–480, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Start all five with ordinary colours, fixed exterior and the registered A then B order. Every holder counts its continuing records, including waits. Every comparison uses a fresh copy. Keep misses.

Just before release give 480 the [signed port pulse](../row_27/port_pulse.md) exp(±iθP), θ = π/6. On A it waits. On B it meets 483. At that second record 483 checks the transported ray P. Supply single-site addressing, alignment and a common chart orientation chosen so the native ray runs uniformly over the [twelve calibrated rays](../consensus/volume_response.py#L16-L22) relative to the input. This can be done by preparing common rotations of the five colours. It does not assume the native ports by themselves form this set. Common rotations preserve the unpulsed sign readings. On the invariant reference one native ray already gives the same answer.

Write p for the unpulsed odd probability on 483–480 before A, p′ just after A. Let S be the plus hit probability minus the minus one. With c = (1−cos θ)/2, the first active work W is the change from idle in the mean [B generator](../../SPEC.md#the-local-comparison), in radians per continuing count. The other B contact and all electric readings are unaffected at this comparison.

    S = (3p′−1)/6,         W = (π/2)c(1/3−p′) = −πc S.

To see the first identity, name the two ray tests X on 483 and Y on 480. Write F for the swap, T for the free quarter turn. Then T†XT = (X+Y+i[X,F])/2. The signed response effect is i[T†XT,Y] = −(X−Y)²F/2. The setting averages of X,Y are I/3 and of XY are (I+F)/12, giving the claimed effect. The pulse commutes with Y. Since X+Y is conserved at the contact, the measured shift at 483 is the opposite shift at 480. This is a directed colour transfer. Reversing the free turn in a control reverses S. A common pulse on both ends gives zero signed response in this measurement.

For either pulse sign the average channel on the addressed colour replaces it by an independent uniform colour with probability c and otherwise leaves it alone. Expand exp(iθP) = I + (exp(iθ)−1)P and use the same two moments. Thus the odd probability increases by c(1/3−p′). Independently the replay measures W by [repeats](live_source.md) on both B links with and without the pulse. No reading of the initial colour precedes the signed experiment.

## An end calibration and its failure control

Let Q be the sum of the five [local scores](source_transport.md#1-and-2a--what-flows). The pulse changes only the final two terms at launch. The last is 2p. Its neighbour is the active odd probability on 481–483 plus 2p′, since 480 waits. Replacing 480 makes both p and p′ equal to 1/3. The incoming score J during A on the **unpulsed** trial is 2(p′−p) by continuity. Thus

    Δq₄ = 2c(1/3−p),    Δq₃ = 2c(1/3−p′),
    G = (π/8) ΔQ = W + (π/8)c J.

For every input stationary over a sweep, p′ = p since B preserves the end sign. So π/8 is forced if a fixed multiplier on ΔQ must reproduce this end work with W nonzero. The reference suffices to set it. This uses a pulse at an end with a preceding wait. No arbitrary duration interpolation enters.

| 480 launch | 483 plus hit | Minus hit | Incoming J | W | G |
|---|---:|---:|---:|---:|---:|
| Reference | .305969 | .360698 | 0 | .011517 | .011517 |
| Uniform | .326923 | .339744 | 0 | .002698 | .002698 |
| Second harmonic | .294672 | .371995 | 0 | .016272 | .016272 |
| Moving minus | .312500 | .354167 | −.5 | .008769 | −.004384 |
| Moving plus | .312500 | .354167 | .3 | .008769 | .016660 |
| Unread mark | .312500 | .354167 | −.1 | .008769 | .006138 |

For the prediction use just the launch sign p and the second-record hits. For the check recover G over five visits via the independent [weighted repeats](source_transport.md#five-visits-suffice-on-every-input) on pulsed and idle copies. Absolute error ε per probability costs at most 5πcε/4 on the prediction, 13πε on the check and 8πε on the measured W. At ε = .00001 the errors are below .000003, .00041 and .00026 respectively, sufficient for both signs. These are required measurement precisions. Stored rates use units of 10⁻¹⁰.

**Change the address.** On the same stationary reference, pulse either 291 or 290 before the first A contact. Both give W = .01151747 there. G is .01151747 or .01875984 respectively. The common end calibration fails at the interior address. At 290 the ratio G/W changes from 1.629 to 1.500 on switching to the uniform preparation. At ε = .000001 the two intervals are on opposite sides of 1.6. Neither preparation nor controller cost is included in W. The comparison measures a change of active material action under a supplied intervention. Its identification with conserved mechanical energy would require an independent work balance including the switches and controller.

## Regional consequence and limit

For general inputs the same signed comparison reads every active odd probability as 1/3+2S. To do this at a later stop, supply the one-site impulse as part of the terminal analyser on an undisturbed prefix, then take one free turn. The receipt lists the right-to-left hit pairs by visit, outer then inner. The [five-visit inversion](source_transport.md#five-visits-suffice-on-every-input) gives all five launch scores. The tests compare them with the travelling launches' separate branch measurements.

Mix the 480-pulsed reference into the idle reference with small probability, withholding the preparation flag. Each affected score increases at rate 4W/π per unit mixture. Thus the [three conditional entropy slopes](regional.md) are

    (s/190)(4W/π)(0,9,26) = (0,.00038210,.00110384) nats.

The test checks them directly from the nine-channel distributions. The **full last triple** would behave differently. Its alternating answer has probability zero at the reference and c p₀/9 ≈ .00166632 on the pulsed trial. Indeed the alternating projector traces to the odd projector divided by three, and replacement supplies I/3. The entropy resolving that new outcome has an infinite right slope at zero mixture. A formula restricted to the original 26 channels cannot be carried across the pulse.

For [G2 and G3](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293) this supplies an end-work calibration and a local transfer test of the conserved source on the colour path. A colour transfer has no established conversion to spatial momentum. Identifying the source with material stress at matched proper volume, with common units and a geometric variation, remains open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.mechanical"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_mechanical"
~~~
