# Does the impulse response survive the collision?

**At both tested speeds the compact pair recovers its pre-collision response within .000070 at four delays.** A pair launched as two separated signals can come close to the same late drift, yet misses the early drift and late phase. The two comparisons together distinguish the preparations. Neither supplies a rest energy.

[Observer frequencies](after_kick.json) · [Motion and decoder](after_kick.py) · [Checks](test_after_kick.py) · [Return identity](kick_identity.md) · [Initial impulse](../row_02/packet_kick.md) · [Collision](passage.md)

## Keep the clock and the detector fixed

Use the same zero-field Level 4 path of 200 holders from 4174 through 175, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated follow-ups on its recorded contacts and priorities. Five continuing records per holder including waits give a sweep. Compare the isolated two-upper target used to prepare the collision with the left two reports after [the free three-signal flight](outgoing.md). The incoming test uses the target before adding the probe. Keep the same width .034, placements and two probe settings d. Repeat the split control at d = .58.

* At count 390, apply the usual forward alignment. In order x < y < z, record only the pass flag z−y ≥ 10. On pass transfer the rightmost upper to an orthogonal address register labelled z, vacating its seat. Preserve the alternatives for x,y. This map is isometric because the three indices are recoverable. On failure score zero in every subsequent comparison. The three pass probabilities in table order among outgoing launches are .999952, .999469 and .983688.
* The remaining two reports now have all 200 seats available. Apply the supplied phase exp(ikX) with X = (x+y)/4 − 50, in two-site cells. Use separate copies at k = 0, +.06 and −.06 radians per cell. This operation factors into a local phase per occupied seat. All positions and separations at launch have the same probabilities. The reference for this test is the same kicked input held on a bypass. Any common evolution of the stored third address cancels.
* Apply inverse alignment to relaunch the pair, then native motion and the forward analyser. The two alignment operations are supplied outside the flight count. Each forward prefix uses 664 turns in eleven layers. Run the pair for n = 1, 8, 16 or 32 sweeps. A fresh copy stops once at each requested delay. There is no further gap test. [Leaving all three in flight](continued.md) is a different comparison.

## Two readings with different controls

Let wₖ include the pass amplitude and stored address, μ = ‖wₖ‖². For an isolated incoming pair μ = 1. The aligned two-signal motion V acts on x,y alone. Record the terminal sum of the two addresses converted to X and the frequency y−x ≤ 4. On fresh copies use a controlled delay and bypass. Record the two port frequencies ‖wₖ ± Vⁿwₖ‖²/4 and the two with ± replaced by ∓i. Differences give the real and imaginary parts of Rₖ = ⟨wₖ,Vⁿwₖ⟩. Each pair sums to μ. At one sweep and zero kick this is the earlier [marked comparison](outgoing.md) with the gap imposed on both sides.

The JSON gives all scores per original trial in billionths. The table divides the centre by μ to give the conditional mean Xₙ(k). It keeps the lower of the three close frequencies per **original** trial. For positive k = .06 form

    drift response = [Xₙ(k) − Xₙ(−k)] / (2nk)
    phase response = −arg[Rₖ R₋ₖ / R₀²] / (nk²).

Both are signed, in squared cells per sweep with radians dimensionless. The second uses the principal angle of the ratio. The delay, aperture, impulse and reference are part of the reading.

| Preparation | Drift at 1 | Phase response at 1 | Drift at 32 | Phase response at 32 | Close at 32 |
|---|---:|---:|---:|---:|---:|
| Compact before | −.069631 | −.069642 | −.250163 | −.248239 | .998428 |
| Compact after .58 | −.069631 | −.069642 | −.250146 | −.248232 | .998374 |
| Compact after .86 | −.069625 | −.069640 | −.250099 | −.248170 | .997854 |
| Split before | −.248067 | −.248484 | −.246947 | −.227714 | .001637 |
| Split after .58 | −.247560 | −.248432 | −.246553 | −.226699 | .002465 |

The compact comparison uses all four delays. At 32 sweeps the split control's drift lies within .004 of the compact response. Its phase coefficient differs by more than .020. At one sweep the drift contrast exceeds .17. The two contrasts give a stronger test of persistence than a late drift alone. The size of the first-sweep shift also shows why an abrupt phase impulse must be distinguished from preparing a [moving stationary mode](pair_inertia.md).

**Precision.** The .000070 comparison concerns deterministic calculations with calibrated impulses. At every tested delay |R|/μ exceeds .953 and μ exceeds .983. With absolute error ε in each port, the phase response error is at most 4 asin(2√2 ε/(.953 × .983))/(nk²) away from phase wrapping. At ε = 10⁻⁷ this is below .00034 at one sweep and .000011 at 32. With error 10⁻⁶ in each conditional centre the drift error is at most 10⁻⁶/(nk). These tolerances resolve the separation controls. To resolve differences below the short-delay tolerance would require a finer calibration. The script keeps all stored address alternatives and replays the native collision. The tests compare the aligned pair computation to independent priority propagation. A phase applied only to the stored register leaves all responses unchanged.

**Limit.** The observed persistence is a response of the left two reports after a supplied extraction. It establishes neither the identities of the incoming constituents nor their energy of formation. At an exact return the two infinitesimal coefficients [must agree](kick_identity.md) for any unitary motion. A common phase on the two-upper flight cancels from the measured curvature. A rest-energy test must detect an independently calibrated change in the amount of stock while accounting for the source.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$p.after_kick"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_after_kick"
~~~

With the matching Collider checkout, set `LDC_ROOT` to that checkout for the first command. The [native replay](passage.mjs) verifies the Level 4 wiring and reads the signed exchange columns from the pinned WebAssembly kernel. The multi-signal propagation and detector are in the research code.
