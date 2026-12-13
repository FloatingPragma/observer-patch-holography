# Would a travelling quantum pay for motion?

**One quantum per transfer preserves an exact count and sends a detectable pulse. It fails two independent comparisons.** The far signal arrives outside the original reach and the energy inferred from one visit misses the next. Keeping all twelve signed port directions does not resolve either problem.

[Simulation](emission.py) · [Records](emission.json) · [Checks](test_travel.py) · [Why changing the packet alone fails](APERTURE.md) · [Isolated comparison](ISOLATE.md)

Use the [Level 1 archive and calibration](WORK.md). These are proposed experiments distinct from registered v4. Hold three colours at 36, 39 and 74. Put the lower at 10 and leave 11 and 13 empty. Orient A = 10–11 and B = 10–13. Project the original mean Y onto ker Cᵀ, preserving the electric divergence. Supply the transverse c5 vacuum and zero central flux. The translated electric reading y equals E minus the active charge write, 3 on the occupied tip link, zero otherwise. All comparisons at distant seams use their actual electric readings with the known static offset removed.

## A comparison that respects the two fronts

Take the original [joint action](../joint_field/ACTION.md) once on A, then let the translated field coast freely for one count. Compare to holding the lower at 10. Inside the electric exponential put w² = g² + (y_A+3/2)²/36². Average (g sin(wu)/w)² over the calibrated Gaussian and over 0 ≤ u ≤ 1. The integrated occupation is .18152090. The terminal arrival at 11 is .49919476. These are different measurements.

The [impulse identity](SCHEDULE.md#where-the-measured-difference-comes-from) gives a translated output shift −3K e_A D in both y and ℓ, with D the integrated occupation on this input. In coasting the shift in y becomes −3(2I−K)K e_A D. The exterior electric operators on the two [specified panels](APERTURE.md) therefore retain their full held distributions. But 6–20 sees a second-stop mean shift of **−(2/45)⟨D⟩ ≈ −.00806760**. It is nonzero by the positive first response. The free input and the bounded impulse have finite second moments.

Consequently the output has no finite maximum transverse occupation. A simulation with a strict cutoff can approximate these readings but cannot reproduce all the exact exterior distributions and the interior signal simultaneously. The experiment shows neither energy conservation nor a particle of infinite energy.

## Replace one isolated oscillator by a packet

Take the [same field modes](../joint_field/vacuum.py) with real electric lift F and amplitude rotation z = exp(−iθ), where cos θ = 1−λ/2. At each visit advance the translated field freely and then apply the exponential of −i times

    g ( |j⟩⟨10| a†(vⱼ) + |10⟩⟨j| a(vⱼ) ),    g = π/4.

Supply a distinguished centre and the same ABAB timing. Choose vⱼ proportional to F⁺ K eⱼ with unit norm. This puts the outgoing electric amplitude on the original first front. The choice and the conversion are additional assumptions. The generator commutes with total transverse occupation plus the centre projector, since every creation removes one centre occupation.

After one A and a coast the mean on the sharp launch is zero, because the field alternatives carry distinct positions. The excess second moment on link r is 2 sin²g |(F z v_A)ᵣ|². At 6–20 it is **.02929671**. At 5–21, outside the second front, it is already **.00027427**. As a separate check supply the coherent input (|10⟩ + α|11⟩)/√2 with the same translated vacuum and with free phases corrected. The tip with no quantum is a spectator. For α = ±1, ±i the signed mean is sin g Im[conj(α)(F z v_A)ᵣ]. The real-phase launches reverse the far signal. The imaginary-phase launches give zero there. The [independent matrix test](test_travel.py) checks all four. The [two-panel result](APERTURE.md) applies to every packet on this chart.

## Why a single energy gap fails

To conserve a diagonal field price Σ wₖ nₖ plus Δ times the centre occupation on every input, compare the centre vacuum to each tip mode with a nonzero transfer amplitude. Commutation requires **wₖ = Δ** throughout the packet. Conversely this equality suffices on those modes. Here the [contact is cyclic](REMOTE.md#why-a-distant-receiver-sees-the-whole-transverse-space), so all 26 modes participate. The free quadratic χQ has weights sin θ, and the unwrapped step generator has weights θ. Neither is constant.

Even fitting a gap to the first mean χQ gain per quantum gives .74001292 on A and .74275230 on B. Repeating the same visit, with a free step between conversions, leaves a price residual of **−.00900887** on A and **−.00736526** on B. A common number is conserved. These weighted energies are not.

## Port comparison

Repeat with the [balanced five-label reference](PORT.md) and its signed translations, supplying its phase correction. The actual write at tip j is −q for input charge q. All labels then have the same field vector conditional on arrival at 11. Count all attempts. After ABAB the acceptance is .35564408. All 904,320 booked probabilities equal the old ones times that acceptance within 2 × 10⁻¹⁶. The calibrated joint rank is 12 and falls to 6 with an unread label copy. This checks the original booked detector on this preparation. It adds no free gauge premise and gives no reason to adopt the conversion.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.local_energy
.venv/bin/python -B -W error -m "$m.emission" --mounted
.venv/bin/python -B -m pytest -q -p no:cacheprovider -W error -o consider_namespace_packages=true --pyargs "$m.test_travel"
~~~
