# A sixth observer predicts the work of nine cycles

**Holder 288 can distinguish two preparations that agree on the shorter five-holder histories.** Its own colour returns after 14 and 16 records predict the difference in switching work at 18. A local pulse on 288 also costs less in the second preparation. Neither result requires an entropy weight to calibrate the work.

[Simulation](probe_work.py) · [Readings and exact coefficients](probe_work.json) · [Independent checks](test_probe_work.py) · [Original contact histories](lag_reserve.md)

## 2a · Release the existing neighbour

Use the [Level 4 path](shared_relays.md), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The archive supplies the contacts. The follow-up preparations and probe measurements are simulated. Keep the same exterior, including the same charged holders. Add the enrolled bridge from the previously parked colour at 288. The order on 288–291–290–481–483–480 has priorities 22,21,24,1,2. Number the links from zero. A visits 1,3 and B visits 0,2,4. At each continuing record a holder exchanges or waits. Compare from the same aligned release. All five electric readings 1,2,3,4,−1 remain fixed.

Prepare the five original holders in either the reference or its [rival through lag two](lag_reserve.json). Use the listed weights divided by 10¹⁰. They match the earlier frequencies within 10⁻⁹. For an independent contrast take those same reference weights plus or minus the [matched variation](nested_stress.md). Give 288 a random one of three orthogonal colours, independent of the preparation. Have 288 remember the chosen colour without reading any other holder. On fresh copies stop at n and measure whether that colour returns. Denote the frequency by Tₙ. Keep every trial. Symmetry gives the same answer for each initial colour.

For a separate comparison at even n measure the [active price](../../SPEC.md#the-local-comparison) just after switching back to A. Use the [repeat tests](live_source.md) on holders 290 and 483 across that next A. With repeat frequencies r and t, the two odd probabilities are 3−4r and 3−4t. The generator mean in radians per continuing count is

    H_A(n) = 31/108 + π(6−4rₙ−4tₙ)/2.

Each visit preserves its own generator. Consequently the sum of changes on switching generators up to that return to A is

    Wₙ = H_A(n) − H_A(0) = 2π(r₀+t₀−rₙ−tₙ).

This compares undisturbed histories on separate copies. No controller price is inferred from an interrupted trajectory. It is the net work on the active register under the specified switching convention. Turning just link 0 on and back off contributes zero in each B because its exchange sign is conserved during B. The other switches matter.

| Change in preparation | ΔT₁₄ | ΔT₁₆ | Predicted and checked ΔW₁₈ |
|---|---:|---:|---:|
| Rival less reference | .0011076502 | .0000450035 | −.001733349 |
| Plus less minus | .0000691962 | −.0000210199 | −.000320031 |

All four net works are positive. The first comparison reduces W₁₈ from .041544515 to .039811166. At six records the same preparation change **increases** W₆ by .00008354. The signs depend on the chosen stop.

## What one observer can predict

Whenever the short histories match exactly on the [ten stationary lines](branch_bounds.md) of the original five, the two returns imply, to displayed coefficient accuracy,

    ΔW₁₈ = −1.925893 ΔT₁₄ + 8.885222 ΔT₁₆.

For the general rule take the first four columns 1,x,y,z of [the simultaneous histogram](lag_reserve.md). Append o,e for each setting in the receipt's `through_lag_two` order. Append T₁₄ and T₁₆. Select the zero-based columns listed in the receipt, take their scalar product with the rational coefficients, and multiply by π/2. This version predicts W₁₈ for **any** mixture in that family, including imperfect matches. No work reading of a test preparation enters the prediction. The two stops were chosen after exploring the responses.

At absolute error 10⁻⁶ per frequency and fixed calibration the predicted contrast costs less than .000229 radians of error, since the nonconstant coefficient norm after multiplying by π/2 is below 114.33. Including all eight raw repeat errors in the check gives less than .00028 radians. For exactly matched histories only the two returns are needed and the sum of absolute coefficients is below 10.82. These are required resolutions.

**Verification.** Use the eleven [integer trace probes](boundary_signals.md#rank-and-the-missing-entropy) on the five holders. By colour symmetry fix the initial probe colour and embed each column into that subspace of the six-holder inventory. For j cycles multiply by the five factors I+iS in visit order per cycle, omitting common phases. Call the resulting matrix V. Pull back the terminal colour match projector or the sum of the two A odd projectors by V and divide by 2⁵ʲ. The calculation uses Gaussian integers before division. Even at nine cycles the Gram entries and sums of absolute product magnitudes are bounded by 4 × 2⁴⁵ before dividing the odd sum numerator by two. Contract with the scaled probes using unbounded integers, removing their factor 2520. The original five-holder parity readings are rotation invariant and agree on the corresponding binary probes before rotation averaging.

On the kernel of all lag-two records, the accumulated rank of the returns first increases at 10 and 12. At odd counts 288 has just waited. Work at even counts first adds independent directions at 6 and 8. The pair 14,16 also spans the two missing directions. Solving the linear identity on all eleven probes gives the receipt's exact coefficients. Separate propagation checks the readings on all four preparations.

**Erase the memory.** Before each B supply a fresh independent random colour at 288, retaining only the last choice for comparison. The last return is always 2/3. Tracing out 288 after its exchange replaces the original five-holder input X after BA by half X plus half its version with 291 discarded and refilled uniformly. A stationary difference matching the lag-two records has [zero discarded marginal](lag_reserve.md) and therefore halves each cycle. Its two A signs still agree. All even work contrasts vanish on exact matches. The reset apparatus has its own unpriced cost.

## A separate local work measurement at 288

On fresh copies stop just before the eighteenth visit, with B active. Ignore which colour was supplied at 288. Compare idle with a [π/6 colour pulse](../row_27/port_pulse.md) addressing only 288, leaving the other holders alone. Read the 288–291 repeat across B. Its odd rate p just before the pulse gives the active gain

    W_pulse = π(1−3p)(1−cos(π/6))/12.

Indeed the averaged pair is invariant under common rotations, so its density is a linear combination of identity and swap. The swap coefficient is (1−3p)/12. Conjugating one side by the pulse changes the swap trace factor from 9 to |2+exp(iπ/6)|². Both signs cost the same. The replay infers the idle p from the still unaltered sign after B. The independent check inserts each pulse before B and measures the generator difference directly.

| Preparation | Idle repeat | Pulsed repeat | Active gain |
|---|---:|---:|---:|
| Reference | .670147567 | .669914391 | .001465089 |
| Rival | .670035309 | .669809653 | .001417840 |

The change is −.00004725 radians, resolved against four repeat errors of 10⁻⁶ each costing at most .00002514. The smaller plus-minus pulse difference is unresolved at that tolerance. The pulse is a supplied addressable work intervention. No pulse is used in the nine-cycle prediction.

## 2b · What the comparison leaves open

**The net work alone fails as a shared volume coordinate.** Repeat the comparison on the [exact hidden directions J and Y](two_volumes.md), using J in place of the rounded rival difference. Both leave the inner modular reading unchanged. The [single-coordinate condition](volume_direction.md) therefore requires a volume derivative ratio J/Y equal to the whole modular ratio, above 13.47 with its errors. The simulated work changes are −.00173335 and −.00032003 within 10⁻⁸. Including eight repeat errors at 10⁻⁶ in each contrast still gives a ratio below 6.7. Any differentiable conversion using W₁₈ alone has the same derivative ratio or zero response. This excludes that interpretation under the stated common-coordinate and leading regional assumptions.

The contrast distinguishes material responses on a changed release. It does not give an isolated energy to 288, a conserved mass increment or a proper time conversion. Neither response has been identified with stress at matched proper volume. The [mass comparison](contrast_mass.md) needs that independent identification as well as a calibrated area and entropy ceiling.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.probe_work"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_probe_work"
~~~
