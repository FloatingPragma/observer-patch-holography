# A local material reference during active exchanges

**The magnetic signal changes and both material hands keep their rates.** At face 9 the signed difference between the two source energies reaches 0.015526346078 in magnetic units at comparison 27. At 13–15 two separately prepared hands still give the [parked-clock predictions](../../../metric/README.md#compare-two-marks-without-driving-the-source) between the same two received marks.

[Coherent propagation](measure.py) · [Counts and four magnetic means](readings.json) · [Symmetry and timing checks](test_material.py) · [Optical line comparison](../README.md)

Use the complete Level 4 chart of release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a. Keep the same two charge arrangements, separate minimum fields, c5 vacuum, pulse tour and two local transitions as the parked test. The receiver adds a clock to the four source stocks. The clock charges respect the reflection, leaving the source work contrast unchanged. The c4 electric factor has no additional sector bias.

Send opposite unit loops from 429 at 0 and 24. Reverse both signs on another bank. Now apply $(I+iS)/\sqrt2$ at 512–768 at comparisons 8, 12 and 18. The slot choices are commissioned. The code retains all 16 coherent histories including both initial words. It recomputes the mean current from the change in outgoing word probability at every exchange. The four magnetic columns are the changes from parked, in units of $10^{-12}$, for positive launch high and low work, then negative launch high and low. Take half the difference of the two high-minus-low comparisons. Neither the negative nor positive pulse uses a selected final source outcome.

Face 9 identifies the same leading marks at 6 and 30 by subtracting a matched copy omitting the relevant pulse. No gate has occurred before the first mark. All three precede the second launch, so their contribution cancels exactly in the matched subtraction by linear free propagation. The second mark would be ambiguous in the raw total field. Read the hand on both marks with opposite pulse signs. The signed phase advances in radians are

| Balancing colours | Prediction | Higher work | Lower work |
|---|---:|---:|---:|
| 5, 10, 62 | −0.558080919 | −0.5580833 to −0.5580789 | −0.5580830 to −0.5580786 |
| 1, 2, 62 | +0.198147563 | +0.1981456 to +0.1981500 | +0.1981453 to +0.1981497 |

These intervals use the [same simultaneous 99% sampler bound](../../../../pentagon_light/proper_frequency/README.md) with $2^{46}$ simulated trials per binary mean. The magnetic means have rounding only. Both placements use one clock edge. This is a reference for the [source-sensitive returning light line](../README.md) in a separate protocol.

## Why the reference survives any sequence on the source edge

The [finite permutation check](test_material.py) fixes 13 and 15 separately, preserves each balancing charge pattern and exchanges 512 with 768 and 256 with 1024. Consequently

* The minimum electric solutions for the two source words are reflections of one another. Each clock minimum is even. Its inner products with these two solutions agree. The joint longitudinal energy is therefore independent of the source word on each hand arm.
* Reflection on oriented edges commutes with the transverse projector and the free rotations. In face coordinates reflection also reverses the orientation of each circulation. The clock write on 13–15 is even and the source write on 512–768 is odd. Their projections are orthogonal after **any** number of free rotations.
* The transverse vacuum factors on the two parity spaces. A common optical pulse displaces each factor separately. Every isolated source exchange acts only on the odd factor and the source labels. This holds also for the full charged swap within a partial exchange. The local dressed hand comparison acts on the even factor and the hand labels. Tracing over the source and odd radiation leaves the same hand fringe for every fixed sequence of these exchanges, including no exchange.

This argument assumes the same marks, common pulses and no postselection. If new source gates intervene after a launch, the times picked by a detector must be checked again. At fixed endpoints the **first derivative** of the signed hand difference is also zero for simultaneous release of all contacts. A single insertion can depend on the initial relative sign only by connecting the two source words. They differ at both 512 and 768. Only the connecting exchange can do that. A subsequent common tour avoids both sites, and the parity calculation removes the term. This last argument does not extend to multiple insertions on other contacts.

The contrast excludes a common rate change as the entire optical effect on these instruments. It leaves open a gravitational contribution shared between the two work preparations or one revealed by different geometry, probes or continued release.

From RER with the adjacent Collider checkout run

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.clock.material.measure --verify
python -B -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam/openwave/row_27/phase_source/stationary/clock/material/test_material.py
~~~
