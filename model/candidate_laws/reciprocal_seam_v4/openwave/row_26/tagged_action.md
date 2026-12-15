# A positive exchange reading for the full class slope

**G or B can read the entropy slope from the two odd bits already available.** A second instrument uses a positive sum of mean exchange prices without access to their joint distribution. Both work when pair prices also change. The experiments differ in which visits carry a record and in which copies receive phases.

[Exact checks](test_tagged_action.py) · [Price and phases](source_variation.md) · [Conserved extension](singlet_modes.md)

## 2a · One copy per trial

Use the [same nine holders and uniform triple reference](nested_screen.md). Level 202 radius 3000, seed 2026120202, release 20261203-electric-seams-v1, manifest SHA-256 4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47. The registration is archived. These comparisons are simulated follow-ups. Keep all three colours at equal charge and the exterior fixed. Count continuing records including waits from just before DG. Use GH then GI at G on 2,3 or BF then AB at B on 4,5. Supply aligned launches and the stated detectors. Count every outcome.

In the [price experiment](price_noise.md) record the two sharp odd bits \(u,v\). Preserve coherence within each parity. Write \(U,V\) for their means, \(C\) for the sum of the three odd probabilities **before** the first internal turn and \(w\) for the switch probability. The first reading dephases the next odd projector into the average for the other two pairs. Therefore \(C=U+2V,\ w=U+V-2\mathbb E[uv]\). The [class decomposition](class_screen.md) gives
\[
 -dZ=d\big[(\ln2/3+\ln3/10)C-(3\ln3/10)w\big].
\]
At the uniform blank \(dS=-dZ\) for the logical entropy. Thus the measured slope is the change of the mean score
\[
 (\ln(32/27)/15)u+(2\ln2/3-\ln3/10)v+(3\ln3/5)uv.
\]
All weights are positive. A single parity misses the fixed-pair changes, as do the two means alone. This minimum concerns the available individual parity questions. A direct collective instrument would be another choice.

Equivalently weight the first exposure by the coefficient of u and the second by the coefficient of v plus the coefficient of uv times the earlier bit. On each measured branch the two exchange generators contribute \(\pi/2\) times those weighted bits in expectation. This is the generator derivative on a coherent recording of the instrument with the indicated controls. The weighted score itself needs only postprocessing. Keep the electric phase fixed or subtract its branch contribution. This does not price the recording or feedback device.

## Separate mean prices, no feedback

On new copies make no measurement at the first turn. Read only the second odd bit. With probability \(8/9\) first book phases \(-2\pi/3,+2\pi/3\) on the singleton colour at H,I or F,A respectively. These are [eight and four bookings](../row_27/singlet_phase.md) before release, commuting through earlier visits. Otherwise leave the launch alone. Call the pooled odd probability D. Keep U,V from the separate untagged parity experiment. Then
\[
 \boxed{dS=\frac{\ln2}{3}dU+
 \left(\frac{2\ln2}{3}-\frac{\ln3}{2\sqrt3}\right)dV+
 \frac{\sqrt3\ln3}{2}dD.}
\]
Each mean multiplied by \(\pi/2\) is the derivative of its active exchange with respect to its own fractional exposure at the native point. No exposure change is needed to measure the price. A uniform error \(\epsilon\) on each of three measured differences costs less than \(1.34\epsilon\) in the inferred entropy slope.

**Proof.** For every common-rotation invariant input before the tags,
\[
 D=2/9+V/3+\sqrt3(1/45+C/15-w/5).
\]
The [test](test_tagged_action.py) expands the two phase factors in \(1,i\sqrt3\) and verifies both coefficients by integer traces against all six permutations. These span the invariant inputs, including imaginary cycle coherences. Substitution proves the formula. Alternatively cycle the placements of three input sites uniformly on diagnostic copies and apply the [reversed quarter-turn tags](source_variation.md). Their average second odd rate \(p_-\) obeys \(dS=(\ln2/3-\ln3/12)dC+\ln3\,dp_-\). The cube-root setting avoids those permutations.

For a steady launch the untagged second odd rate **without** an earlier mark equals U. Indeed the change of outer odd probability (HI or FA) over the two turns is half of U minus half of that unmarked rate. No other contact touches either outer holder. Thus the passive ninth of D can use U on this domain.

## Controls and scope

* On the [matched changes](matched_sources.md), \(dU=dV=0\). The inferred slope per unit w is \(-3\ln3/10\). Reversing both tags reverses it, omitting both gives zero, and recording the first parity on the tagged copies also gives zero. The tag convention matters.
* The steady tangent \((F-F^\dagger)/(84i)\) of the original sweep has \(dw=0\) but changes the sum of the three swap means by \(84/672\) and \(136/672\) at G and B. The entropy slopes are these changes times \(-(\ln2+0.3\ln3)/6\). The switch alone misses them.
* The [sweep average](singlet_modes.md) of either full score gives the same conserved operator up to a constant on the singlet, since they agree on every stationary input. Tags can leave the singlet during the diagnostic. The original free release uses neither tags nor recording. Its ordinary first-order exposure changes [miss the fixed-pair drives](source_variation.md#why-adjusting-only-the-local-clocks-fails).

**2b · Still open.** A positive comparison of exchange derivatives does not select a physical duration or strain. The energy and work of the apparatus, the [independent proper boundary](physical_balance.md) at the same volume, and the common stress calibration remain separate premises.

Replay from the repository root

~~~sh
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.openwave.row_26.test_tagged_action
~~~
