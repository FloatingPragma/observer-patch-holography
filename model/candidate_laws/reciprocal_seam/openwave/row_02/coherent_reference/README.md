# Can the partner supply the missing energy reference?

**OW-02 remains Open.** The receiver can tell whether a pulse was applied to one or two weak loads even though both deliveries have charge −e. When both the receiver and the partner get the pulse, the difference disappears. This closes a loophole in the [earlier energy test](../native_mass_identifiability/README.md). Even granting coherent preparation across different loads leaves the energy offset invisible to detectors that conserve the total load at common exposure.

[Receipt](readings.json) · [Calculation](measure.py) · [Collider kernel check](columns.mjs) · [Independent controls](test_comparison.py) · [Phase proof](Coherent.lean) · [Charge proof](Reflection.lean)

## A comparison that can detect a phase

Use the [matched deliveries](../catalogue_balance/SUPPLIER.md) at Level 202 footprint 79044661257994. A (1553752664) sends to B (1553752667) and takes the delivery back. H (1553752688) is the original partner. On one alternative A splits the double with H before sending. On the other A splits it after the return. Supply a balanced coherent control of the order on a fresh copy. Apply one field update during the wait. Compare the same count of one continuing record under [c3 and c6](../../../SPEC.md#declared-construction). Neither a coherent choice of order nor the following detector readings were acquired in the archive.

Keep both private coins. Record the control in one of two settings X and Y and record H at the end. The probability of H upper is ½. On this outcome the early delivery is the negative single L with neutral U at H. The late delivery is the double D with vacancy V at H. Both orders produce the same electric translations at the same times, including zero on the split. The field evolution on this outcome is identical for any common initial field. The timing controller must leave no other record of the order, and the apparatus phases must match. A copy of that order is the control for loss of interference.

During the wait, apply two opposite port directions at B with the same signed setting. Their weak projectors sum to the identity. With θ = ±π/6 the product is exp(−iθ) on a weak single, its determinant exp(−2iθ) on the double and 1 on vacancy. The replay checks all twelve starting directions. Treat the two pulses as a single booked word with the field parked. For each retained coin the native split amplitude is −½. For early and late amplitudes a and b including this coefficient, the joint positive reading is the sum over coins of |a + b|²/4 for X or |a + ib|²/4 for Y. The other half of the trials end with H lower and remain outside this joint event.

| Applied word | P(Y+ and H upper) | P(Y+ given H upper) |
|---|---:|---:|
| Idle | ¼ | ½ |
| Positive at B | ⅜ | ¾ |
| Negative at B | ⅛ | ¼ |
| Positive at B and H | ¼ | ½ |
| Positive at B with the order copied | ¼ | ½ |

The signed settings at B measure the difference between one and two local weak loads. Applying the same word at H gives the other load its turn on the early path. The two alternatives then each receive two turns in total. Repeating the calculation with a quarter turn per load on every path leaves **every** bin unchanged. The pulse is a calibrated drive. It supplies no free rest phase.

## What if the preparation itself combines different total loads?

Count vacancy as 0, each single as 1 and the double as 2. Include every material reference. All 55 repair and 49 full exchange terms preserve the sum N. The pinned Collider WebAssembly amplitudes, collars and electric changes agree with the independent Python columns. The 55 by 49 write W keeps the complete output marks at a common incident flux. Its columns are orthonormal. A reversible completion on blank and written labels is

    J = [[0, W*], [W, I − WW*]].

The replay checks J² = I and all 142 nonzero entries for conservation of N. The strict echo and inverse are supplied reader operations under c1. Port turns act within a load, charge and clock pointers keep the material count, and the free electric step changes no material label. Auxiliary controls in this test carry no material. A detector that uses a material reservoir must count it too.

[Coherent.lean](Coherent.lean) proves that sums, compositions, scalar multiples and adjoints preserve this property. At a complete output j of load n, every nonzero summand in the amplitude comes from the same input load n. A common phase z(n) therefore factors out even for arbitrary coherent inputs. Its modulus is one. Every complete and grouped probability is unchanged. Feedback selecting the next operation by a recorded branch preserves the conclusion on each history with common exposure between interfering alternatives. This extends the [mass theorem](../../../../../../paper/tex_fragments/PARTICLES_RECIPROCAL_SEAM_EXCITATIONS.tex#L686) beyond a classical mixture of input loads.

**Sensitivity control.** Grant a superposition of (L,V) and (D,V) at equal charge, deliberately removing the partner difference. The 104 echo bins, five populated, agree at four successive quarter turns per load. Undo the echo and supply a detector projecting onto the equal sum of these two inputs. Its positive probabilities are 1, ½, 0, ½. This extra detector mixes different total loads. It tests the decoder and would need its own physical reference. Even this contrast would price D against L, leaving L against V to be established.

The [released pair memory](../../row_04/released_memory/README.md) can recover a phase between two placements. Both placements have one load at each end. Even unequal local durations give the same added phase to those two words. Here a hypothetical phase per load per local tick would instead change the early versus late phase by a multiple of the difference between H’s and B’s counts. They have equal counts under the declared schedule. A separately calibrated difference in proper duration and a measured coupling could evade the common-exposure premise. [Clock check](../stationary_time/README.md)

## Could equal opposite masses fix half the pair energy?

A [weak complement](../../row_08/NATIVE_CHANNEL.md) interchanges L with U and V with D. It reverses the +3 change of exchanging L with V. Test it on the **same starting single** using A’s other neighbour, 1553752996, with charge +1 third. The archive authenticates the quiet contact at slots 0 and 2. On a replica exchange those stocks. A's summed outward change is +4 thirds and the neighbour reads −4. Two separate sharp bookings check both sizes on this rim. A and B record (+3, −3), while 1553752999 and 1553752996 record (+4, −4). Each booking returns to zero. The +4 booking at A itself is a prediction.

Starting the mirror at U gives charge zero. Its summed change can only be −3, 0 or +1 thirds while the [cut invariant](../../../SPEC.md#electric-seams) holds. Even choosing another common starting stock cannot reverse both tests. A −4 change would require starting at +1, and a −3 change from there would require the absent −2. For any fixed region with n > 0 sites admitting all independent stock combinations, the extrema −3n and n force a reflection to send n−1 to −3n+1. The former occurs and the latter cannot. [Finite proof](Reflection.lean)

This excludes extending that charge reflection to the full alphabet. A restricted composite could have another symmetry. Even within the weak complement, adding an energy k per load shifts an addition by k and a removal by −k. Their sum stays fixed. Equality of the **absolute** energies would need an independent premise and the [precursor price](../NEUTRAL_PAIR_THRESHOLD.md).

## Decision and replay

A direct total work measurement with B occupied versus empty, holding H neutral and accounting for the supplier, would bypass both tests. The shift E → E + kN changes that comparison by k. The present data leave it undetermined. Neither the 511 keV calibration nor an independent second use can be claimed. The electron, muon, tau and a scalar with these internal readings remain indistinguishable here.

Release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The first command uses the mounted archive and adjacent Collider checkout. The remaining checks use the research checkout alone.

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.coherent_reference.measure ../large-defect-collider --verify
d=model/candidate_laws/reciprocal_seam/openwave/row_02/coherent_reference
python3 -B -m pytest -q "$d"
cd Lean
lake env lean -j1 -DwarningAsError=true "../$d/Coherent.lean"
lake env lean -j1 -DwarningAsError=true "../$d/Reflection.lean"
~~~
