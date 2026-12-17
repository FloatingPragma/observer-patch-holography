# Independent review of the v5 colour release

**OW-04 · Local Partial. Expected OpenWave mark ⚠️.** The
[criterion](https://github.com/openwave-labs/openwave/blob/54a6e47987a948829da9086a06579c59dbdfeb08/MODELS.md#L105)
is “the particle state persists in free evolution.” I credit one
distinguishable colour excitation on the released pair. At every chosen
stop F and A can find the original colour, and at every odd stop one more
unmonitored visit distinguishes a coherent split from a copied order.
The preparation succeeds on **219/8192 of all attempts**. The claim of
unit recovery is conditional on that preparation.

## What the primary records establish

I checked the [extract](panel.json), the [primary replay](custody.py)
and the independently published [central contacts](../../cloud/receipts/level202-r13952/catalogue/central.json).
The [tests](test_custody.py) verify the manifest and central file hashes,
the 23 predecessor comparisons among 22 homes, and the exact fresh
branch counts. The bounded extract is a measurement input. This review
did not rehash the full Level 202 arrays.

* Shot zero on the [registered run](README.md#replay) has currents
  +1 and −4 in thirds at H on HT and HF. F ends with colour 1 beside
  A's 2. These are primary records. F and A have appointment codes
  9 and 4. There is no booked sibling readout or archived free motion.
* On fresh copies the terminal guard alone admits 459/16384. Of these,
  21/459 = 7/153 are replacements. H starts empty and meets T first.
  Requiring H to arrive single at X removes the X replacement. With T
  changed to 3 the replacement can even match the two final labels.
  The earlier report is essential. Every failure counts in the denominator.
* The common guard precedes the free comparison. The doubles at C and H
  lie outside the [finite release domain](../../SPEC.md#release-and-detection).
  FA is the whole eligible component in this trial. This gives no evidence
  that a double would dynamically reflect an incoming excitation.

## What discriminates persistence

Equal electric charges make the link phase common. The [release matrix](../../../reciprocal_seam_v4/dynamics.py)
used by [v5](../../dynamics.py) has amplitudes (1−i)/2 and (1+i)/2.
[Custody.lean](Custody.lean) takes this single visit as its input.
In `ReciprocalSeamV5.Custody`, `retained`, `readings` and `periodic` prove
unit total probability, A's four readings 0, ½, 1, ½, and exact recurrence
for all counts. The [terminal checks](custody.json) include 37 and
1024–1026 visits. A position need not be fixed for the tag to persist.

The second stock supplies a distinguishable partner with the same load
and electric charge. Neither of those measurements resolves the motion.
Independent random holds and exchanges preserve the tag and pass the
first frequency. They miss the second. At an odd stop an unread copy of
the order preserves **both** terminal frequencies at that stop but removes
the subsequent contrast. For the common guard, let Pᵢⱼ denote the
unconditional frequency of order ij after that last visit. Then

    W = |P₂₁ − P₁₂| − P₁₁ − P₂₂.

`quadrature`, `oddStop` and `copied` give W = 219/8192 for the coherent
release and zero for its copied control. `separable` proves W ≤ 0 for
any finite mixture of product inputs to the calibrated last visit.
This tests coherence **before** the final interaction. It assumes the
same sign and gain of that interaction and common preparation across
copies. `stability` bounds the error in W by 4ε for absolute error ε per
frequency. An observed W above 4ε excludes the separable bound. To
guarantee this even under the worst errors about the predicted rates,
require ε < 219/65536. The reported probabilities are calculations.

## What limits the verdict

The [maintainer review](https://github.com/openwave-labs/openwave/blob/54a6e47987a948829da9086a06579c59dbdfeb08/openwave/xperiments/m10_oph/research/findings/m10_4_maintainer_review.md)
and [pin decision](https://github.com/openwave-labs/openwave/pull/754)
distinguish a persistence result from independent selection of its
decisive ingredients. The 0.94 floor in that comparison was an author's
benchmark. I apply no universal numerical floor. The v5 case selects a
visible route retrospectively and supplies isolation, repetition and
terminal access. Colour conservation holds beyond FA by the exchange
symmetry. The four-count coherence cycle uses the declared half exchange.
Neither establishes self-binding, persistence under arbitrary outside
contacts or a lifetime in proper time.

**Independent check on the timing guides.** The [timing design](../echo/RETURN_PLAN.md)
selects four homes for a different question. I counted 62 directed
simple paths of that size in observer 0’s connected central panel. For one tag
among equal-charge spectators of one other colour, multiply the three
adjacent visit matrices in any of the six orders. In each case the
characteristic polynomial is (z−1)(z+i)(z²+iz−1), a divisor of z¹²−1.
Thus any tag position returns after twelve complete periods. Copying
the order immediately after the first split makes two orthogonal
equal-weight branches. Completing the same cycle then gives return
probability ½. At a whole period j with position probabilities pᵢ,
copying the order and completing twelve periods gives Σᵢ pᵢ² because
the remaining operator inverts the prefix. I reproduced all 24 × 13
[home probabilities and gaps](returns.json) by exact matrix products.
For any two consecutive whole-period choices, at least one copying gap
is ½ or larger. This removes dependence on the specific FA route.
The twelve-period test depends on guide size. All 82 directed five-home
paths give 176069/2097152 at the launching end at twelve periods.

For a stronger test, specify the release set using the recorded enrollment
and terminal loads alone before inspecting the colours. On every eligible
tree component of a fixed panel, count attempted and unique-tag launches,
compare recovery at several stops and keep the components that miss a
return. Test an intervening unread order measurement on matched copies.
Separate recovery of the colour from recurrence to a particular address.

From `Lean/` run
`lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v5/openwave/row_04/Custody.lean`.
The [Python replay](README.md#replay) covers the finite input and detector
premises separately.
