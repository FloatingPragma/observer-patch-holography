# Empty the companion chamber before weighing the nine

The whole reaction changes sign when the companion can move to an adjacent vacancy. A separate comparison against **two empty sites** predicts the reversal. After accounting for the companion and the electrical return, the neutral nine still register more energy per local exposure than the positive nine. A second reading that repeats just the interior exposure agrees. Neither measurement identifies any energy retained when a stock leaves the active meter.

[Design](DESIGN.md) · [Calculation](cycle.py) · [Counters](receipt.json) · [Scalar proof](Cycle.lean)

## One target and two independently timed regions

Use the [stopped alternating triples](../return_threshold/README.md) with the same nine occupied holders. Keep both contacts to the tenth holder 1557806850 closed to material exchange and include both electric prices. In N that holder has the upper weak stock, in P the lower. The incoming and outgoing readings there are (0,0) for N, (2,−1) or (1,−2) for P in thirds. Thus the P return costs R=5a/18 at electric duty a. These two contacts stay on during each comparison. No price is assigned twice.

Add an active exterior chamber consisting of the tenth holder and its vacant neighbour 1557806862. Its one full exchange can now act throughout the dwell. Select its lowest line on the two possible stock placements. No charge sign enters that selection. A separate neutral exchange at 1557806898 and 1557806910 reads sin²(t/2) to calibrate the action t on the first branch. The exposure switches and the relation of exchange and electric action are supplied. These are simulated comparisons on the [enrolled links](../../row_02/charged_recoil_grating/closed-enrollment.json), release 20261203-electric-seams-v1, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.

**Empty chamber.** On one arm, accept the exterior stock at the tenth holder and move it two swaps to 1557806863 before the dwell. On the other arm wait first, then do the same operation. Both finish with the same stock parked and the same seam readings. Reverse the swaps to reset. Repeat with parking at 1557806861 one link farther. The nine remain in the same filtered preparation on both arms. Every swap of the lower into a fresh vacancy leaves three thirds of current on one more link. The parked electrical work above the original exterior return is therefore ra/2 for a path of length r. For the upper it vanishes. The intermediate prices are in the receipt. Reversal restores the initial electric budget. The instrument does not price the switch hardware or discarded attempts.

Compare the two paths with phases 0 and π/2. For amplitudes x,y the four joint probabilities are |x±y|²/4 and |x±iy|²/4. Subtract each pair and divide by the sum of the first pair to recover the complex phase on equal magnitudes. The angle divided by 1/8 action reads the occupied lower-line price minus the parked price. Double the dwell to check the predicted phase. Recording the arm erases both differences.

| Duty | Upper | Lower at r=2 | Lower at r=3 | Corrected lower minus upper D |
|---|---:|---:|---:|---:|
| 1 | 8 | 7.19098301 | 6.69098301 | +.19098301 |
| 1/2 | 8 | 7.60961180 | 7.35961180 | +.10961180 |

Each entry is a rate against the appropriate blank. Omitting the parked electrical cost would give a negative difference and disagreement between distances. The two-site check is simple. With p=0 for the upper and p=1 for the lower the occupied diagonal prices are 8½ and 8½+ap/2 from one vacancy wall and the leg field. The dressed hop is −1/2. Both vacancies together have zero price. The occupied lowest eigenvalues differ by D=1/2+a/4−√(1/4+a²/16), consistent with the measured rates.

## Predicting a sign change

On fresh copies use the [reversible pickup](../return_threshold/PROOF.md#reversible-pickup) before or after the dwell. Require the stock at the tenth holder at pickup, and the selected product line at the end. The exact map on the retained columns is the old pickup times the entrance projector. The two generators act on separate factors with the same scalar return. The code contracts the original signed words and propagates the six product amplitudes. Use one and two hand actions. At full duty the joint line pickup probability is 0.00000649514. Failed attempts remain in the counters.

Let A be the neutral minus positive price per interior exposure. For i interior and j exterior exposures during one fixed return interval the measured rate is

    Q(i,j) = iA − jD − R.

The old stopped reading Q(1,0) and the independently measured D predict Q(1,1) and Q(1,2). Their difference tests the empty reference. Repeating only the interior gives A=Q(2,1)−Q(1,1), independently of the allocation of fixed return work. It agrees with Q(1,1)+D+R.

| Duty | Stopped | Both | Twice exterior | Twice interior | A |
|---|---:|---:|---:|---:|---:|
| 1 | +.05100678 | −.13997622 | −.33095923 | +.18880833 | +.32878456 |
| 1/2 | +.01880086 | −.09081094 | −.20042274 | +.06687880 | +.15768975 |

Both P orientations agree. Reversing the pickup reverses the rate. At full duty, nested cuts on this same N line read (+.212690, +.425381, −.212690, −.212690, −.212690) e at distances 0 through 4 from the middle occupied rank. The half-duty signs agree. The computed phases are below 1.4 radians at the first dwell. The second readings agree with phase doubling to 10⁻⁸ in complex amplitude on the rounded ideal counters. This is a model check, with no finite sample or apparatus precision claim.

**How much depends on where the return is counted?** Assign a fraction f between zero and one of the two existing return costs to the positive group. The neutral excess A−fR is at least A−R, the stopped positive readings .05100678 and .01880086 at the two settings. The [allocation lemma](Cycle.lean) checks this implication. Both the calibrated chamber ordering and the signed neutral profile follow on the monitored preparation. This budget includes neither an independent translation standard nor work to remove the supports.

## What the vacuum reference can settle

A term proportional to minus the **locally activated** charge changes both A and D by the same z. The joint Q(1,1) misses it. With z=−1/2 at full duty the target rate reverses to −.17121544 and D to −.30901699. Both independent measurements detect that change.

An **always-on** price per conserved charge stays with the parked stock too. Adding z to the assigned A, D and charged parking cost changes neither the whole rate nor the empty comparison. At repeated exposures that term accrues just once over the common interval. Every complete arm has total zero charge. Thus all neutral-cycle probabilities, including the two local pulse differences, agree for opposite assignments of this retained energy. [Cycle.lean](Cycle.lean) proves the two cases. In particular, taking z=−2 would make the assigned full-duty A negative while keeping every recorded price. This reassignment is a bookkeeping ambiguity in a total-neutral chamber. It does not show that a physical apparatus supplies a hidden term. The local derivative distinguishes the amount that responds to the timed contacts. It cannot test whether a rest contribution follows the stock outside them.

On the total-neutral arms, transferring a constant multiple of conserved charge from one regional account to the other is only a change of allocation. The measurable signal for a term coupled to the local clock is the changed-arm test above. The physical question is whether the contact and electric prices exhausted by these activations are the entire rest generator. The [tagged construction](../../row_13/TAGGED_COMPOSITES.md) supplies the contact generator and the monitoring.

For [OW-14](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L116) the remaining calibration would have to show that a local clock advances the entire free rest contribution of the same identified body, including the response of the reservoir and supports. Here the body is held on the monitored stopped ring and the empty sites are a local reference inside a charged preparation. The [moving guide](../independent_mass/README.md) has a different charged return. No recoil shell or transfer of that identification has been assumed.

## Replay

From RER with NumPy and SciPy run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_14.reference_cycle
d=model/candidate_laws/reciprocal_seam/openwave/row_14/reference_cycle
python3 -B -m "$m.cycle"
python3 -B -m unittest -v "$m.test_cycle"
(cd Lean && lake env lean -j 1 -DwarningAsError=true "../$d/Cycle.lean")
~~~
