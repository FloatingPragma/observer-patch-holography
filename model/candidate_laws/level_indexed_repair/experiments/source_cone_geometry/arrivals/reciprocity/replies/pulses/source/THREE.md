# Can a clock tell whether the source or the date changed?

**With up to two extra units on fifteen sites, three separated signals determine both the placement and the appointment modulo 144.** The date belongs to observer 370's count of payments from 375. A third unit can make all three clocks lose one appointment together. Even four further readouts then give the same false confirmation.

This result uses level-indexed repair v0.1. The final law remains open. [Design and control](THREE_PLAN.md) · [Contacts](three_design.py) · [Native acquisition](three_settle.py) · [Reader](three.py)

## 2a · What the clocks measure

Take complete Level 3, placement one, seed 52579, ordinary priority. Each of three paths starts at a different neighbour of collection. Every working register starts with one resident. Allocate 7,612 units to secure the first 260 visits at 31 suppliers. Keep the remaining 38 at 0 less the source purchases. All visits use the ordinary rule. Compare whole settlements in both traversal orders. The two [ticket routes](three_design.py) have 14 contacts each. They share the first contact and then fork at 375.

Pick an intake at 370 identified by its incoming ticket from 375. Follow the immediate issues along the routes and match the receipts at the next observer. At 520 and 284 the terminal reference ticket numbers exceed the original by seven. The reader checks this for every appointment. Each instrument reports the phase of a rolling window of 144 intakes.

| Reader | Reference payments from | Records whether this payer missed | Offset |
|---|---:|---:|---:|
| 520 | 609 | 273 | 7 |
| 284 | 287 | 275 | 7 |
| 370 | 375 | 277 | 0 |

Commissioning uses the first paid directions of the fifteen sites extracted from their own books. The rule computes the undisturbed positions from this information. An actual blank comparison is used only to score the failure control. The joint decoder receives three calibrated phases. It gets no absolute tickets, source labels, earlier source report or stock readings.

For example, add one unit at 368 and one at 539. Their weights on their own paths are 3 and 55. At reference ticket 206 the three corrected positions are 59, 7 and 62. The relative steps of 92 and 3 from the first position select this purchase alone. Restoring its two shifts makes all three read 62 modulo 144.

## 1 · How many paths does this need?

Take d sites on each path, \(d\ge2\). Use \(Q_{-1}=0,\ Q_0=1,\ Q_j=3Q_{j-1}-Q_{j-2}\), weights \(Q_0,\dots,Q_{d-1}\), and modulus \(q=Q_d\). After calibration suppose the three positions read

\[
           (k-W_1,\ k-W_2,\ k-W_3) \pmod q ,
\]

where \(W_i\) is the sum of the added weights on path i. The same unknown k applies to all. Allow at most two additions across the three paths, with repetition.

**Three positions determine both the placement and k modulo q.** To see this, suppose a second triple V gives the same readings for a possibly different date. Each triple has at least one zero. The differences \(W_i-V_i\) all agree modulo q.

* If the triples share a zero position the common difference vanishes. All totals lie between zero and \(2Q_{d-1}<q\). They then agree exactly. Since each next weight exceeds twice its predecessor, distinct sums of at most two weights never tie. Compare the largest weight with different multiplicity after removing common terms.
* Otherwise take a site index i with \(W_i>0=V_i\) and an index j with \(V_j>0=W_j\). Then \(W_i+V_j=q\). Together they use at most three weights, since two on each would force a common zero on the third path. Write \(h=Q_{d-1},\ l=Q_{d-2}\). Even \(2h+l\) falls short of \(q=3h-l\) because \(h>2l\). Three copies of h overshoot. There is no such sum.

Subtract the first measured position from the other two. The proof makes this pair of differences a unique key for the placement. Restore its weights to get k. **Two paths cannot suffice** in this class. One extra at each head makes both positions look one appointment earlier. Three such additions fool three paths. This limit assumes a reader of the calibrated positions alone with an unknown start. An extra saved observation changes the problem.

The [head formula](FRINGES.md) makes these positions measurable on the five-site paths. A full window of 144 readings, with 55 omissions, gives the unique integer intercept a modulo 144. Its largest discrepancy \(144C_j-55j\), over prefix counts \(C_j\) including the empty prefix, equals a. Subtract the intercept for the unperturbed path with the observed opening directions. Multiplying by 55 inverts the 55-place step because \(55^2=1\bmod144\). Finally subtract the offset along the ticket route.

For the phase shift from extra units use the [weighted account](README.md) with the actual cyclic order. The [transition check](../../../../../../../test_phase_source.py) considers all 243 starting hands on each path and all 21 local purchases. For each of the three sets of doors the latest entry into the designated orbit is turn 62. The general decoding proof concerns positions. This orbit check establishes the link from grants to those positions for the paths used here.

## 2b · Predictions and the limit of agreement

The [reader](three.py) predicts the sequences from 368 to 375, 527 to 520, 282 to 287 and 381 to 370. At each appointment it uses the decoded date, the recovered weights and the calibrated cyclic orders. No sequence being predicted supplies a head reading. Each of the four comparisons uses the same apparatus as the clocks.

| Seed and priority | Placements within the promise | Correct joint answers | False answers on the extra control |
|---|---:|---:|---:|
| 52579, ordinary | 136 | 6,392 | 47 |
| 53461, reversed | 19 | 893 | 47 |

Each placement covers 47 overlapping windows at tickets 206 through 252. The same 144 positions are revisited many times. The independent enumeration of the phase table checks all 19,584 admissible combinations of placement and date modulo 144. These counts describe the table separately from the 157 complete openings.

All 4,250,304 withheld bits agree, including those under the false interpretation. On the two three-unit controls all seven windows actually equal those in the corresponding blank one ticket earlier, on all 92 comparisons for which both windows are enrolled. The openings still differ in their early records and the reference tickets differ. A reader retaining those can ask a different question.

This gives source discrimination on a known class of preparations. The shared supplies, matching events, initial directions and presumption about the number of sources matter. A common shift of the instruments remains an alternative to elapsed time. The comparison supplies neither a proper duration per payment nor an energy conversion.

Run `python -IBS three.py` here. With NumPy and a C compiler, `python -IB three_settle.py` replays the complete openings and verifies the recorded prefixes and fingerprints. The reader pins the compressed archive by SHA-256.
