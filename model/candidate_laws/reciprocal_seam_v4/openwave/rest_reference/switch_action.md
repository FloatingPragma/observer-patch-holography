# Can the holders hear the work of switching contacts?

**An extra repeat of each contact on separate detector copies lets three holders infer both the phase of a stationary line and the cost of changing visits from charge alone.** Reversing contact order reverses the first switch cost and leaves the phase correction unchanged. Even when both switch costs vanish, a correction of .14050 radians per sweep remains in the transition. The phase discrepancy cannot be identified with unpaid switch work.

[Predictions](switch_action.json) · [Calculation](switch_action.py) · [Checks](test_switch_action.py) · [History meter](charge_energy.md) · [Transition](transition_clock.md)

## Which measurements?

Take the [twelve catalogue settings](energy_index.md#what-the-same-two-contacts-do-together), for example A,H,B = 1442341204,1442341236,1442341207 on panel 00. Release 20261203-electric-seams-v1, Level 202 radius 13,952, seed 2026120202, manifest SHA-256 da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07 supplies the preparations and ordering. These are simulated follow-ups with fixed exterior, parked faces and the electric writes retained. Every holder counts continuing records from release including waits.

Supply the lowest stationary ray in each known parity under interchanging upper and vacancy. Selection uses the calibrated sweep. The estimator uses no measured sweep eigenphase. On separate copies ask where the lower is at launch and immediately after each visit. Each leaf acts only once per sweep. Its initial and final probabilities agree by stationarity, so the whole charge profile stays fixed at these stops.

On fresh copies after visit one or visit two, **repeat just that visit once** as a terminal analyser. Keep the same electric prices, including the waiting link. Record the lower position after the repeat at count two or three respectively. This detector is supplied outside the undisturbed evolution. It uses the registered local rotation and no adjustable duration. A mark of the lower position between the visits changes A's repeat frequency by more than .00118 in all 48 tests. For example the first even repeat on panel 00 gives .252985, or .273454 with the mark.

## Work and phase from the same action

Let h₀,h₁ be the [source generators](../consensus/lapse.md#the-finite-action-and-a-conserved-part-of-its-derivative). Integrating each constant visit gives Vⱼ = exp(−i dⱼ hⱼ). On a stationary branch take the discrete cycle phase θ = −arg λ where V₁V₀ v = λv. Use the duration variables dⱼ only for differentiation at one. Differentiating that eigenvalue equation and contracting with the incident ray gives

    ∂θ/∂dⱼ = mⱼ = ⟨hⱼ⟩ just before its visit,
    ∂θ(1+t,1+t)/∂t at zero = m₀ + m₁,
    ∂θ(1−t,1+t)/∂t at zero = m₁ − m₀.

The first combination is twice the stationary duration response per count. The second equals the mean change of generator at the first switch because each visit preserves its own mean. The second switch returns its negative. Electric terms cancel across each instantaneous change, leaving π/2 times the difference of the two odd exchange probabilities at that boundary. At the first boundary on panel 00 the odd-mode charge records predict a change in odd frequency of −.114152. The two separate exchange analysers read .369931 on A–B and .255779 on A–H. Both frequencies stay the same at the other boundary, where the subtraction reverses. A physical receiver of this work has not been identified.

To compute both quantities from sharp frequencies, let Eᵢ be the sum of squared fields divided by 108 when i has the lower. For the visit from A to leaf j, write l for the idle leaf, g = π/4 and

    d = (Eⱼ−E_A)/2,   w² = g²+d²,   b = E_A + d + g,
    r = Eₗ + 2g [odd parity].

The lower at l has frequency p and price r. The other two positions have active generator bI−gX−dZ, with X the reciprocal exchange and Z the position difference A minus j. Let zₙ be that probability difference after n repeats from the incoming ray, with z₁=z₀. Rotating about the axis (g,0,d) gives a constant part dC/w² and a sinusoid of angle 2w, where C = ⟨gX+dZ⟩ on the active part without renormalizing. The three-term cosine recurrence gives

    C = (w²/d) [z₀ + (z₂−z₀)/(4 sin²w)],
    m = pr + (1−p)b − C,
    a = ⟨V⟩ = p exp(−ir) + exp(−ib)[(1−p) cos w + i C sin(w)/w].

Detuning is nonzero on every setting. At resonance this inversion fails. For the two incident rays v and V₀v the product a₀a₁ = λ |⟨v,V₀v⟩|² fixes the cycle phase. The correction θ−m₀−m₁ is the difference between the measured cyclic phase cost and the sum of its two derivatives modulo a whole turn.

## Compare the same transition

| Panel | First switch, even | First switch, odd | Odd minus even duration per sweep | Phase gap |
| --- | ---: | ---: | ---: | ---: |
| 00 | +.002578 | −.179310 | .985211 | .862172 |
| 10 | −.002578 | +.179310 | .985211 | .862172 |
| 06 | 0 | 0 | .938152 | .797652 |

Reversing order starts the same stationary cycle one visit later. On 06 leaf reflection also exchanges the visits, so reflection followed by conjugation takes the sweep to its inverse. This fixes each simple stationary ray up to phase and equates the two generator means on that ray.

Use the initial upper-at-B transition weight M of the [timing comparison](transition_clock.md). The charge reconstruction predicts its sign contrast M cos(n Δθ) at 1, 22 and 23 sweeps on all twelve panels. On 00 the respective predictions are .086737, .132350 and .074197 per original attempt. They agree with the separate charge histories within 10⁻⁸ numerically. The transition reader still needs the coherent timing control and its own calibration.

At absolute error ε = 10⁻⁶ per position rate, assume the specified stationary preparations and exact generator calibration. Each z costs 2ε. The bracket in C is a convex average and w²/|d| < 45. Thus C costs at most 90ε and each m and complex a at most 92ε. All |a| exceed .75, so the gap error is below 4 asin(92ε/.75) < .000491. Including the initial weight allowance gives less than .00231 on each prediction, before the separate transition readout error. These are sensitivity requirements. A common price shifts each visit mean and phase equally and leaves the gaps and switching comparisons unchanged. No absolute mass or physical time standard follows.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$p.switch_action"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_switch_action" "$p.test_transition_clock"
~~~
