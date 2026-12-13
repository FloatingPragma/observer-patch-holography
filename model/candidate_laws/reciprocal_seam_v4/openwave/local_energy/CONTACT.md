# When does the charge pay for the field?

[Design](PLAN.md) · [All six launches](contact.json) · [Coherent path calculation](contact.py) · [Independent checks](test_contact.py)

**Moving the exchange to the midpoint cancels the earlier gain on the random launch. Each sharp launch still misses its energy balance.** One alternate rule does give exact balance at a fixed contact. Its remote signal can be explained entirely by the preparation.

Use the [original balanced lower and upper](../joint_field/FIRST.md) at 10–11, with 13 held outside. Take the two sharp orders, the strict difference, the sum and both relative phases ±i. Use the same electric translation J = 3 with the lower at 11. On fresh terminal copies compare the lower frequencies, the odd sign of the whole exchange, the signed electric mean at 0–3 and the [three acquisitions](../joint_field/ENERGY.md) giving the free price. Electric means and prices are differences against holding the lower at 10. One contact corresponds to one matched comparison. No intermediate measurement or variable duration is assumed.

## Moving one exchange pulse

Write D_p = exp(−ipχ E²), R = exp(−ig(I−S)), B for the magnetic operation and F = B D₁. Take U_p = B D_(1−p) R D_p. Use χ = 1/108 and g = π/4. This comparison on a circuit separates the electric and exchange operations. Neither the **registered bridge** nor the earlier joint electric exponential is this product.

| Electric fraction p before exchange | Change of χQ+g(I−S), sharp 10 | Sharp 11 | Equal mixture | Strict difference |
|---:|---:|---:|---:|---:|
| 0 | −.0231770 | .0231770 | 0 | −.0090758 |
| 1/4 | −.0097553 | .0090569 | −.0003492 | −.0034737 |
| 1/2 | .0045345 | −.0045345 | 0 | .0004636 |
| 3/4 | .0196364 | −.0175411 | .0010477 | .0027080 |
| 1 | .0354938 | −.0299063 | .0027937 | .0032694 |

The [previous trace argument](../joint_field/ENERGY.md#why-the-sign-of-the-change-is-forced) still holds with D, the time spent on the 11 branch in the electric operation, now pP+(1−p)P′. Here P′ is the projector after the exchange in the input coordinates. The trace of P P′ is cos²g. The equal mixture therefore gains exactly

    χ J² Kₐₐ p(2p−1) sin²(g)/2.

Only p = 0 or 1/2 can pass this test for a nonbridge and a nontrivial transfer. A [scalar check](Reach.lean) verifies the roots. For the sharp launch at 10 put β = (K E₀)ₐ = 4/9 and V = 5.27910048… the initial electric variance. The change of the field term is

    χ sin²(g) [J² − J p β − J² Kₐₐ p(1−p)].

This follows from the same two shears with P initially zero. The final exchange sign has mean sin(2g) sin((1−p)χJ²) exp(−2[(1−p)χJ]² V), by Gaussian averaging of the relative phase. Subtract g times this mean to obtain the sharp residual. Both possible fractions fail. The [stronger result](INVARIANT.md) also excludes a large class of interaction corrections.

## A working balance on one fixed contact

As a diagnostic change on a charged circuit, rotate by R, let the original field advance, then undo R. Use

    U = R† F R,            H = R† χQ R.

Gauss balance holds at every factor. Conjugation gives U†HU = H for every input. On the translated two-word basis with E = y+J b P, the interaction in the conserved price is

    H − χQ = χ [ J(2y−l)ₐ + J² ] (R† P R − P),    l = h C A⁻¹ Φ.

It depends on both field quadratures. A constant added matter price cannot express it. The bracketed field operator commutes with the word factor. To read H on a copy, apply R and perform the same coasting acquisitions as for Q. The rotation is an extra instrument. The action follows by using the [ordered amplitude Lagrangian](../joint_field/ACTION.md#choices-and-consequences) for the rotation, the original two free factors and the inverse rotation. The conserved quantity is a measurement one can make on the resulting operation. It need not be the logarithm of that operation.

This comparison preserves the one-contact electric support. On a remote seam the final undo commutes with its electric reading. The only new source in the free step is the local charge translation. The first mean at 0–3 is −2/29 for the +i launch and zero for −i. At 6–20 both means are unchanged. The probability of finding a lower originally at 10 at the other end after one contact is .0057779. The [joint exponential](../joint_field/FIRST.md) gave .4989917 with the same initial field. These are easy to distinguish in principle.

**Critical control.** On repeated visits, Uⁿ = R† Fⁿ R. Every remote electric distribution off the active seam is identical to that from rotating once, holding those charges in place, and letting the free field evolve. For example, the sharp-10 transfer probabilities at counts 1–4 are .005778, .017827, .027474 and .031213. The remote means agree with the equal mixture of the two parked orders at *every* count. Terminal location motion by itself can overstate what drove the distant signal.

**Changing partners.** On an independent comparison remove the neutral upper, keep the lower and two vacancies and use the coherent difference of positions 10 and 11. Alternate A = 10–11 and B = 10–13. Each active price is conserved across its own comparison. At each switch compare the incoming price with the outgoing one, in that order. The three signed changes are +.0110363, +.0027229 and −.0117101. Using the same A instrument at the two ends of the [first complete cycle](CYCLE.md) gives a net gain of .0137592. No external work meter was supplied. Reassigning the price whenever a new pair comes into contact leaves a physical gap.

There is also a common-invariant obstruction for these two separate operations on this three-address domain. Suppose the same [diagonal-kernel reading](INVARIANT.md#operation-and-scope) is preserved by U_A and U_B individually. In each rotated basis it commutes with the free F for fixed physical charges. In translated coordinates B† H B = D₁ H D₁† forces a polynomial differential expression by the [commutator argument](INVARIANT.md#why-invariance-forces-a-polynomial). Every off-diagonal entry on the right has a nonconstant exponential from the distinct linear electric price differences. It must vanish. The two electric directions and their difference have nonzero transverse components, as certified by the [rank-two path](../../research/observer_clock/RECEIVER.md). Thus the reading is word-diagonal in both rotated bases. Since their overlap R_A R_B† connects all three words, the three field operators must coincide. Invariance under the 10 and 11 branches makes that common polynomial constant by the [52-direction argument](INVARIANT.md#why-the-field-reading-must-also-be-constant). This concerns conservation at each comparison. The [two-contact proof](CYCLE.md) tests conservation only at returns to the start of a period.

**Scope.** The conjugation is a control for charged contacts on circuits. Applying it indiscriminately to equal-charge contacts would suppress their motion since R then commutes with F. We keep the [registered equal-charge and bridge comparisons](../../SPEC.md) unchanged. No gauge conclusion about a five-label code on a newly active circuit follows from the unchanged booked service.

## Reproduction

The solver enumerates the finite histories of the charge at the pulse boundaries. Each fractional exposure on a tip supplies a coherent displacement −i 2χJ times its electric creation vector times that fraction. Multiply in time order with the [Weyl phases and overlaps](../joint_field/ACTION.md#two-ways-of-calculating-the-same-readings). On a common terminal branch, the normal-ordered free price is the sum of the squared longitudinal reading times χ and the oscillator numbers weighted by sin θ. The displacement also includes the initial coherent background and the terminal charge translation. Subtract the same vacuum and parked reference. The checks recompute the sharp price from the two shear identities, and the repeated-contact probabilities directly from the independently measured field response bank. The path sum uses floating point with no occupation cutoff.
