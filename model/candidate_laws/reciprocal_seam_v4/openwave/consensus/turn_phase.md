# Can one guide answer twice with its own exchange?

**Yes, on a prepared pair of paths.** A separate flag records the first answer. The same two marks then give signed readings **.4999755 and .2500490** for predictions **.5 and .25**. Asking where the left mark is before it travels removes both signals. Here every coherent operation is a sequence of equal-price [v4 turns](../../SPEC.md#the-local-comparison). The preparation, wiring and appointments are supplied.

[Program](turn_phase.py) · [Computed frequencies](turn_phase.json) · [Native controls](test_turn_phase.py) · [Four-site arithmetic](TurnPhase.lean) · [Smeared field questions](guide_control.md)

## 2a · A measurement that leaves a second question possible

Call the two guide reporters L and R, and the flag reader F. Use a path of vacancy seats with neutral label 4 as a mark, zero electric readings and fixed exterior. Use one mark per register. Each reader counts continuing writes, including waits. A turn T acts by aI+bS with a=(1−i)/2, b=(1+i)/2 and S the full exchange. Two turns swap exactly. Route by adjacent swaps and restore the intermediates after each nonadjacent turn. This is a controlled experiment with fresh appointments. It does not assume that an ordinary free release selects these visits.

Represent a letter i by the normalized difference of a mark at two consecutive seats. Two letters give one register of four seats 0…3. A turn within one letter multiplies that letter by −i. Turning both corresponding seats between the two letters acts as aI+bX, with X interchanging the letters. Precede and follow this by a turn within letter 1. The result is the ordinary Hadamard matrix times exp(−iπ/4). This common phase drops out when both letters cover the register.

1. For each register start at seat 1. Turn 12 then 01 and 23. Require seats 0 and 2 empty and route seats 1,3 to 0,1. The surviving amplitudes are (−i,i)/2. Three successes give the ready event at probability 1/8. The other 7/8 are recorded.
2. Line up L,F,R. Apply the Hadamard to each and multiply F's letter 1 by i. Apply the joint sign below between the two letters numbered 1 of L,F and then F,R. Apply the three Hadamards again. The [serial program](turn_phase.py) takes 3,419 adjacent turns after readiness. Read F's four seats. Answers in the first pair give r=+1, the second r=−1. Retain the individual answers. Count departures from the intended inventory separately by final local totals.
3. With ideal joint signs the remaining pair is \((|00\rangle+i r |11\rangle)/\sqrt2\). Each guide parks its 0 letter. Split its 1 letter into the [two pilots](paired_moment.md), E on L and D on R. On the duplicated path each original tap is now a letter. A Hadamard makes E. Two levels of such splits with a sign reversal on the last two taps make D. Undo these same preparation operations after the flight, so the split phases cancel on a return.
4. Arrange the two copies of each guide as contiguous paths by full swaps. Sweep them in parallel through n repetitions of the two free layers. Restore the arrangement. Only this flight uses **2n continuing writes**. The routing, coherent analysis, communication and waits have their own counts. Use the same [central taps](screen_return.md) with enough vacant ends to avoid reflection.
5. For r=+1 both use the Hadamard to read the two letters. For r=−1 first turn within L's 1 letter to measure the other quadrature. Each reports + on 0, − on 1 and zero on every other exit. Score the product. L can wait for F's reply before analysis. A pooled failure outside the one-mark sectors cannot contribute since the final local operations conserve the local totals.

Let W be the product of the two pilot return amplitudes. In the ideal program the branch interference comes from \(i r W\). The two product means are −Im W and −Re W. For each flag use **16 times the difference of unconditional positive and negative frequencies**. This constant includes readiness and the ideal 1/2 flag probability. No division by observed coincidences or successful returns is needed.

| One sweep, per initial attempt | Positive | Negative | At least one missed return |
|---|---:|---:|---:|
| First pair on F | .03613205 | .00488358 | .02148437 |
| Second pair on F | .02832184 | .01269378 | .02148437 |

The other final inventories total about 2.21×10⁻¹⁰. The reference [four-setting measurement](screen_return.json) gives W=−1/4−i/2 independently. The calculations also test zero and two sweeps. Resolving each left seat just after the flag and pooling the answers gives zero for both products, even though all the attempts remain. These are calculated probabilities, with no sampling assumption. An absolute error ε in each positive and negative frequency costs at most 32ε per signed result.

## 1 → 2a · Why only two occupied letters acquire the sign

Pick the two selected letters on four seats. Write A=T₀₁T₂₃, B=T₀₂T₁₃ and C=ABA⁻¹B⁻¹. On zero or one mark C is exactly the identity. On one mark the layers act along the two coordinates of a square and commute. On two marks send an amplitude table on pairs to its four incident sums. This map intertwines every turn with the single-mark turn and has rank four. Its orthogonal row space therefore also sees identity under C. The remaining two-dimensional kernel contains the occupied product

    w = (|02⟩−|03⟩−|12⟩+|13⟩)/2.

On the kernel, complementary swaps agree. Thus A and B act as reflections and C has determinant 1 and trace −1. A conjugate of C by any turn word still fixes the other sectors just identified. Apply the chronological string **0120121201202**, with digits indicating turns on 01,12,02 respectively, to define K. Let H=C K C K⁻¹. On the kernel it has determinant 1 and trace **1/8192**. Hence

    H² + I = H/8192.

The operator error of using H² for a minus sign on the kernel is exactly 1/8192. With fewer than two selected marks this same 456-turn word is the identity. The [Lean calculation](TurnPhase.lean) uses the physical overlap between the two kernel basis vectors. The [independent replay](test_turn_phase.py) checks all four-site populations against exponentials of the registered generator and follows all 220 placements of three marks through the flag program. Replacing the turns by whole swaps fails the joint sign test.

With two uses the ready vector error is at most 2/8192 on normalized input, allowing arbitrary leakage after the first. The total variation error of every subsequent record is no larger. A signed result in the above normalization can differ by at most 8/8192, including the exact 1/8 preparation factor. This test implements a particular two-question preparation and readout. The [general control argument](guide_control.md) separates what follows for arbitrary profiles from the cost of carrying out those longer programs.
