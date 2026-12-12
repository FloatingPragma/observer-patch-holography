# Two moving charge groups on one integer return circuit

**[Which group moves farther after a kick?](../invariant_recoil/README.md)** On the monitored Level 202 ring, compare the response to opposite kicks. At 2³² actions of a separate hand, all nine positions move farther for the positive preparation. At 2³³ they move farther for neutral. At full exposure the immediate work for a small kick has about 3.70% greater curvature for the positive group. This comparison cancels a fixed energy offset per charge. Selecting slower responses reverses the order. These guide readings do not establish a free mass ordering.

**The same nine ranks can change their weak companion and still reach the far detector.** At full electric exposure the detector accepts at least 96.2% of early changes and 89.1% of late ones. The neutral group costs 0.188656 more per ring exposure. Including its companion connection reverses the difference to −0.311344. The comparison identifies the energy of the switched ring on the monitored aperture. The independent reference for free rest energy remains open.

[Exploratory design](DESIGN.md) · [Calculation](check.py) · [Counters and input hashes](receipt.json) · [Checks](test_check.py) · [OW-14](../../solutions/row_14.md)

## What the observers compare

Ten holders on the [enrolled ring](../rank_motion/README.md) report one vacancy and three alternating triples in occupied order. Each triple has two colours and one weak member. The six colours pass the same singlet test. In N one weak member is upper, in P one is lower. A companion at 1557806862 holds the upper in N or lower in P, connected to 1557806850. Both preparations therefore use the same ten stocks. The hand at 1557806863 and 1557806861 reads a neutral exchange probability sin²(t/2), calibrated on its first branch and counted thereafter. These are simulated follow-ups using recorded links from release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.

A stationary return cannot connect the earlier [balanced moving P and positive-centre N](../independent_mass/PROOF.md) by integer writes. Here the observers vary the return during the comparison. They keep the [rank monitor](../rank_motion/PROOF.md), one vacancy, all nine open contacts and ten electric prices. They park closing and leg exchanges between pulses and park face action throughout. Terminal copies read the separations from occupied rank five. Separate copies compare time of pickup. No path or vacancy record is retained during the dwell.

## Two reversible operations

1. To add one third of a unit on every ring seam, take the first colour in station order and the vacancy. Transpose them on the forward arc from vacancy to colour. Restore them by transposing along the complementary arc. Each transposition along m edges takes 2m−1 adjacent dressed exchanges. Every crossed seam gains one third and intermediates are restored. The two arcs cost 18 exchanges in total. Reverse them to subtract a third. The endpoints are unchanged, so the temporary route register can be erased.
2. Exchange the first triple's weak member with the companion through the open chain, then exchange the two remaining weak members. The three weak positions are unchanged. If the exceptional upper was first, the companion remains upper and the P test fails. Otherwise the exceptional lower is in the original exceptional triple. The closing seam stayed fixed, so the incoming return changed from 0 to −3 in raw thirds. Add three turns to restore 0 before the next exposure. The final companion and restored stock positions control the inverse.

The [checker](check.py) uses the [registered swaps](../../../electric.py) on 38,880 supported words per preparation, including every vacancy position. It checks the turn on both sets and the pickup and its inverse on N. The signed pickup matrix G in every vacancy block is exactly diag(0,1,1). The rejected column is retained in the probability budget. Coherent reversible control of the routes, pulse phases, holding, line preparation and exposure switching are supplied. Free dynamics during pulses and the controller's own work are outside this calculation.

## How integer writes balance both returns

Write b for the incoming return in thirds. At each slot set b by turns, then return it to zero after the cycle. Use the leg label as reversible control. Both preparations start at b=0 after completing the pickup or its inverse. The N preparation can start from the earlier [quiet gradient seed](../rank_motion/PROOF.md). The P sector is accessible from N by pickup.

| Relative duration | 1 | 3 | 3 | 1 | Mean b | Variance |
|---|---:|---:|---:|---:|---:|---:|
| N | +1 | 0 | 0 | −1 | 0 | 1/4 |
| P | −1 | −1 | −2 | −2 | −3/2 | 1/4 |

At electric duty a each seam with occupied prefix charge q costs a(b+q)²/18. Its mean adds a/72 to the price at the mean return. Every shape has ten seams. The exchange terms are unchanged. Thus each averaged 30-coordinate operator equals the earlier balanced operator plus **the same** 5a/36 identity. This identity is exact for the generators. It does not replace finite products of noncommuting dwells by their average. The tests reconstruct all electric prices separately from the 27 weak placements in each minority group.

The minimum integer variance at mean −3/2 is 1/4 because every admissible b lies at least 1/2 away. Matching that variance on N with the nearest integers forces weights 1/8, 3/4, 1/8 by the mean and second moment. A static P at −1 has end tilt a/6. Using 0 and −3 equally instead gives zero tilt but raises P by another 10a/9. That alone reverses the measured ring difference while leaving the limiting motion intact. Matching pressure alone would miss this cost.

## One pickup, two timing tests

For the work reading prepare the lowest even N line and receive on the lowest even P line. Interfere early and late pickup with amplitudes x and y. The four joint probabilities are |x±y|²/4 and |x±iy|²/4. The argument of their two signed differences reads the early versus late phase. Recording the arm makes both differences zero. The checker multiplies the four slot propagators, retains all thirty modes, reverses the comparison with reversed slot order, and repeats at twice the first exposure.

Let A be the N minus P price of one ring exposure and D the P minus N price of the leg. The averaged rate for i ring and j leg exposures is iA−jD. The leg sees 0 or 3 thirds, giving D=a/2. Prices below use one hand action. The numerical 256-cycle readings assume a continuous rank monitor.

| Duty | Pickup probability in the averaged limit | Whole A−D | Ring A | Ring alone at 256 cycles | Twice ring less whole at 256 cycles |
|---|---:|---:|---:|---:|---:|
| 1 | .978505 | −.311344451 | +.188655549 | +.188654416 | +.188649913 |
| 1/2 | .916531 | −.166493662 | +.083506338 | +.083505751 | +.083502517 |

The leg-only rates are −.5 and −.25. The largest absolute counter discrepancy from the averaged prediction at 256 cycles is below .000041. The signs in the limit follow from [rational bounds](../rank_motion/certify.py) on both lowest lines. The pickups, shell readings, finite products and movement probabilities use numerical eigenvectors.

For the travel reading use the earlier equal launch of the even and odd lines of N. The opposite detector selects the compact P low line with the vacancy at the other end. Its initial acceptance is below 0.00001. At twice the earlier spacing T=2³² hand actions the averaged predictions are

| Duty | Pickup before travel | Pickup after travel | Even N group charges in e |
|---|---:|---:|---|
| 1 | .962069 to .984540 | .891497 | −.319014, +.638029, −.319014 |
| 1/2 | .885909 to .928415 | .869874 | −.277706, +.555411, −.277706 |

For early pickup let s be the unnormalized transferred launch, r the receiver and Π the two lowest P lines. Add and subtract ‖(1−Π)r‖ ‖(1−Π)s‖ from the propagated two-line amplitude magnitude before squaring. This covers all other phase choices by Cauchy–Schwarz, with an additional numerical pad of 10⁻⁷ in amplitude. Late pickup acts on the propagated two N lines directly. The travel and work experiments share the even line, aperture and G. The travel launch also uses the odd line.

### Finite switching bound

During each slot the uncompressed dwell has norm below 53. There are nine unit exchanges, at most two walls of price eight, ten currents bounded by seven thirds and one leg bounded by three. In the frame restored by the turns, projecting after each slot gives a product of contractions. Over a cycle of length h its first-order term is the projected weighted sum. The second-order integral remainder has norm at most (53h)²/2, by differentiating the product with respect to h and using that all slot fractions sum to one. The averaged exponential has the same bound. Telescoping n cycles bounds the joint probability error by 2(53t)²/n, counting the longer exposure when the ring repeats. This is below 7 × 10⁻⁷ for the short comparisons at n=2³⁷ and for 2T at n=2⁹⁹. These sufficient counts assume ideal pulses and detectors. No controller lifetime or shot precision at that scale has been demonstrated.

## What is still unmeasured

The [mass implication](../../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1954) needs a vacuum reference or a [common recoil shell](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean). Adding an always present λ per unit of signed charge contributes zero to the complete apparatus, including during pulses. Both assigned free differences A and D shift by −λ. At λ=1/4 the assigned ring order reverses at both duties while every observer counter is unchanged. This is the [conserved-sector phase ambiguity](../../row_02/native_mass_identifiability/NativeMassIdentifiability.lean) applied to charge. A term switched with the local exposures would change the ring-only counter and is distinguishable.

The next discriminating test must connect this same moving group to a calibrated vacuum or independent recoil reference. For example, a lower bound above −.083506 on the sum of all missing contributions to the free N minus P difference in the common units would preserve the order at both duties, provided the free group identification also holds. More closed pickups with neutral total charge cannot supply that bound. The earlier [one-gap shell exclusion](../independent_mass/README.md) still applies on its own guide. This result concerns a driven, monitored aperture. OW-14 remains Partial locally with expected 🚧.

## Replay from the research repository

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_14.integer_balance
python3 -B -m "$m.check"
python3 -B -m unittest -v "$m.test_check"
~~~
