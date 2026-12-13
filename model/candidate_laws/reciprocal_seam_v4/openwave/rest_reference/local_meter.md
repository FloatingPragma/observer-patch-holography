# Can the catalogue contacts compare prices without an energy zero?

**All twelve three-home settings give a relative price from local charge and occupancy reports.** Two coherent preparations have identical sharp arrangement probabilities before both visits of the first sweep. The second contact still detects a price difference of .779 to .786 radians in magnitude. After the [random delay](../consensus/lapse.md#a-detector-independent-of-the-sweep-frequencies) the difference is .448 to .455. No absolute field reading, price zero, mode projector or bypass enters the reconstruction.

[Counts](local_meter.json) · [Reader](local_meter.py) · [Checks](test_local_meter.py) · [Catalogue lookup](energy_index.md) · [Sign method on the nines](../row_15/nine_local.md)

## The tests on fresh copies

Take the [catalogue](https://ldc.floatingpragma.ai/v4/catalogue.html#rest) preparations from Level 202 radius 13,952, release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The checks pin the three inputs of the [published energy reader](https://ldc.floatingpragma.ai/LSS/v4-energy.js). Six classes at two supplied gate settings cover 164,592 eligible issuers. These simulated comparisons add no retrospective observation to a catalogue entry.

For example A,H,B are 1442341204, 1442341236, 1442341207 at release/0 entry 4,967. Keep the isolated two contacts, exterior, writes and continuing counts including waits. The [published plus and minus controls](../consensus/three_way.md#what-a-holder-can-distinguish) combine the original arrangement with its cyclic rotation at relative phases ±i. Compare sharp, plus and minus. At each visit use fresh copies to record

* the arrangement just before the visit, from the three charge and occupancy reports,
* the arrangement just afterwards, with A first applying a local phase zᶜ. Use z equal to each cube root of unity, including one. Set c to 0 for vacancy, 1 for upper and 2 for lower.

The pulse and terminal readout end that trial. Later comparisons always start from undisturbed copies. For the delayed test wait a sum of ten independent uniform draws from zero through seven complete two-count sweeps before these same measurements. This samples the conserved comparison within the [calibrated filter tolerance](charge_energy.md#why-five-frequencies-suffice).

## Calibrate the six exchanges

Each active visit pairs the six arrangements into three two-order blocks. For an ordered edge a→b, let p be the swap frequency starting sharply at a. On separate copies supply the positive sum (a+b)/√2 with writes restored. Let R be its probability of a after that visit without a pulse. These local calibration inputs and the relative sign standard are supplied.

Assume a common exchange g(I−S) and a fixed diagonal price V across the two visits. The block rotation U is symmetric. Put ζ = conjugate(Uₐₐ) Uₐᵦ. Then R = 1/2 + Re ζ. On sharp input a, conservation of the active visit mean gives

    [V(b)−V(a)]/g = 2 Re ζ / p = 2(R−1/2)/p.

Alternating the two swaps cycles through all six arrangements. Fix the first price to zero. Five directed gradients recover every price in units of g. The sixth must close the sum. This condition is necessary and sufficient for assigning these gradients to a single potential on the cycle. Reserve a sixth edge moving the lower. Closure holds to 10⁻⁹. Adding .025g to b **only on that active block** preserves all five training edges and violates closure by .025 in those units.

The scale g is also testable. Put x = 2(R−1/2)/p and ρ = √(1+x²/4). The [two-order rotation](../../SPEC.md#the-local-comparison) gives pρ² = sin²(gρ). Each training set includes a neutral exchange with x = 0 and p = .5 and a detuned one with |x| = 1/(3π) in exact model arithmetic. A positive g must be an odd multiple of π/4. The detuned ρ is irrational, so matching its sine square at π/4 forces that multiple to be one by the [two-transfer argument](../threshold_readout/onset_test.md#calibrate-the-exchange-and-test-the-missing-distance).

## Read the sign without measuring a mode

For each of the three choices of z write P(z) for the trial frequency of a. Average z raised to c(a)−c(b) times P(z) over the three choices. The constant and opposite harmonic cancel, leaving ζ r where r is the coherence conjugate(a) b, averaged over any mixture. On the positive calibration this gives ζ/2. Divide by twice that calibration harmonic to recover r. The measured |ζ| exceeds .499 throughout.

The odd frequency is 1/2 minus the sum of Re r over the three blocks. The price in units of g is twice this frequency plus the mean of V/g on the incoming arrangements. A common offset cancels between experiments. The five-gradient forecast withholds the sixth gradient only. Reading an unknown coherence on that edge still uses its own calibration harmonic.

For the example issuer at gate 0 the first visit is odd with probability .5 on both signs. At the second visit it is .749428 on plus and .250572 on minus. No arrangement probability at either input distinguishes the signs because the two cyclic alternatives enter disjoint first-visit blocks. Thus the first price difference **+.783602** needs only the exchange term. The delayed comparison gives **+.453945**. All twelve delayed plus-minus and signed-versus-sharp differences agree with the independently computed [duration terms](../consensus/three_way.json) within 3 × 10⁻⁹ in replay. Changing the priority can reverse the sign. The single sweep and delayed prices answer different questions.

## Resolution and limits

Allow ε = 10⁻⁵ absolute error per reported probability with matched controls. Each p exceeds .499. A gradient costs <4.3ε. For the scale check supply 0 < g ≤ 500. The neutral reading puts g within 1.1ε of an odd multiple G of π/4, even allowing an unresolved |x| ≤ 4.3ε. The detuned reading gives .001405 < ρ−1 < .001408 and .5 < pρ² < .5012. For G ≥ 3π/4 one would have .0032 < gρ−G < π/4 and |sin²(gρ)−.5| > .003. The finite-error test permits no conclusion about unbounded turns.

Each recovered r costs ≤ 2ε/(.499−2ε) < 4.1ε since |r| ≤ 1/2. The largest reconstructed |V/g| is below .213. Each visit in exchange units costs less than (5 × 4.3 + 6 × .213 + 6 × 4.1)ε < 48ε in error. Including g uncertainty, a two-visit difference between two launches costs <157ε radians. These are conditional resolution requirements. Receipt integers use 10¹⁰ per unit probability. Within each panel the cycle lists initial word, exchanged word and visit index. Calibration rows give p then the three positive-input frequencies. Trial rows use sharp, plus and minus in that order.

This reading tests the calibrated contact family on isolated copies. Unknown constants shared by each setting remain invisible. Even an exact cycle closure cannot set an absolute rest price or select a natural gate field.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$p.local_meter"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_local_meter"
~~~
