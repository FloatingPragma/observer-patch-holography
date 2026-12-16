# A contact ruler from the signs of three field pulses

The [earlier echo test](mark_phase.md) mistook marks 1597149480 and 1597149690 for neighbours. Three senders and two intermediate listeners give their correct squared range **3** in signed route units. The new comparison uses the first electric update at the listeners. It requires consistent local turn conventions but no matched starting slots, fitted grid positions or calibrated positive gains.

[Calculation](mark_scale.py) · [Squares](mark_scale.json) · [Direct field and withheld route checks](test_mark_scale.py)

## 2a · Find the other end of a contact

Use the [Level 202 patch, field and outward polarity](mark_fields.md) of r3000, seed 2026120202, release 20261203-electric-seams-v1, manifest SHA-256 4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47. These are stopped follow-ups on registered names. Select even senders with three distinct bounded incident faces. On matched copies send opposite outward unit flux impulses on each of the three slots in turn. All 8,284 odd holders in the component listen on every available slot. Compare the half difference of signed outward electric samples after **one** continuing write. Matching the launch and first update is supplied. No elapsed flight time is inferred.

For a receiver row \(v\), the three answers are \(vA^{-1}u_j^T/3\) for the three sender rows \(u_j\). Only the bounded excited faces contribute. A common background cancels. The three rows are consecutive differences of three face labels. A listener sharing one face has two nonzero answers of opposite sign. One sharing two faces has \(v=\pm u_j\) for a unique j. **One negative at j and two positives** is equivalent to \(v=-u_j\), since both shared contributions have the same sign and every area is positive. For each j retain the listener and slot only if this pattern occurs exactly once. The other end of that contact must be in the list, so every retained identification is forced. A repeated pattern leaves the slot unresolved. Complete listener coverage matters.

The independent numerical replay finds all nonzero magnitudes at least \(1/18\). With unit controls, classify using a dead band of \(1/36\) and absolute errors strictly below \(1/36\) per contrast. Positive gain changes preserve exact signs. A noise guarantee then needs a lower gain bound. Unknown polarity or mixing of slots requires recalibration.

## 2b · Transport the turn convention

Each holder keeps the cyclic order of three slots, including gaps, with an arbitrary local rotation. Use the reciprocal-slot rule of the [patch](../row_26/screen_patch.py). Pick any starting slot at one sender per connected component. On a retained contact the identified peer slot has the same transported index. This fixes the other two indices by cyclic order. Add one count on that index travelling even to odd, subtract one on return. Every circuit must restore both the frame and the counts. The decoder checks these conditions using only the sign matches and local turns.

Between even marks the net counts \(z\) sum to zero. In the class of quadratic squared lengths on additive counts invariant under a cyclic change of starting slot, the only freedom is scale. Extend a form by projection onto the zero-sum plane. Its symmetric matrix must have constant diagonal and constant off-diagonal entries, so on the plane it is a multiple of \(\sum z_i^2\). Set one two-contact turn to unit length. The square is then \(\sum z_i^2/2\). No angles or positions are fitted. The length unit, quadratic rule and its common use between components remain calibrations.

| Senders | Unique slots | Component sizes | Unit links | Squares checked |
|---|---:|---|---:|---:|
| [Five placements](../row_26/port_turns.md) | 101/102 | 16, 18 | 65 | 273 |
| Earlier failed pair plus 1597149688 | 9/9 | 3 | 2 | 3 |
| First 16 eligible names outside the original 1,177 | 44/48 | 1, 7, 8 | 20 | 49 |

Every within-component square matches the withheld [signed route counts](../row_26/screen_inputs.py), including the fresh group with the same rule. Every unit link matches a shared odd neighbour in the registration. These checks reuse the same underlying contacts. The listener graph gives no relative placement between components. The earlier five paired tables follow with the same mean of the two squared lengths.

A local reversal at 1597166611 fails a circuit check. On the three-sender tree alone, reversing the reported order at 1597149668 or 1597149691 gives 1 or 4 respectively instead of 3, with the same peer identifications. This tests the need for handedness in the reduced reader. It does not assert that either reversal is allowed on the registered patch.

The signed comparison measures contacts. Changing only an initial field on a fixed linear channel cannot change these signs after matched subtraction. Neither a source-dependent bending or delay nor a proper length scale follows from this reconstruction.
