# Which joint signal survives a split?

**A group can pass the exchange test and still come apart.** On both nine-owner layouts in the [Level 202 camera](../../row_13/contrast_floor/camera/README.md), a prepared neutral group has a positive centre and two negative outer shells. Its calibrated score for a shared signal stays above seven after two free field comparisons. On separate copies, an observer who gets one imperfect answer about a local charge can disconnect the group while lowering the **mean** field work. Both answers separately retain a score above seven. Some trials cost work. A sharp reading followed by a random reporting error loses the signal.

[Design](DESIGN.md) · [Exploratory follow-ups](FOLLOWUP.md) · [Release record](record.json) · [Split record](separation.json) · [Arithmetic and checks](test_camera.py) · [Lean inequalities](Camera.lean)

## Which records are new?

The archive supplies two strict encounters at [79044659050731](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r7904&id=79044659050731) and [79044659195276](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r7904&id=79044659195276), six retained thirds and the enrolments. The archived totals are (−1,−1,+2) thirds in both overlapping layouts. These count as one pair of encounters. The two seeded colour lists each lack label 2. Their overlap with the desired three-pair singlet is **zero**. The original strict outputs with the other six labels held in place can score at most one.

The results below are **computed on new, commissioned copies**. They use release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. [The camera reader](../../row_13/contrast_floor/camera/measure.py) checks the mounted windows, sector, owner offsets, gateway slots and catalogue shard. The [calculation](measure.py) reselects both layouts. Numbers in the table are storage rows, in the order used by the detector. The receipt gives their native observer offsets.

| Layout | A | B | C |
| --- | --- | --- | --- |
| I | 47957863, 47957858, 47957860 | 48006045, 47957857, 47957905 | 48006089, 48006065, 48006092 |
| II | 47957863, 47957858, 48006047 | 48006045, 47957857, 47957860 | 48006089, 48006065, 48006092 |

**Colour calibration.** Each term of the [three-pair determinant](../../row_13/recovered_constituents/README.md) contains two of each colour. At least two labels must be replaced using returns between the tips and outside single donors. Two suffice. On the measured gates the cheapest pair of shortest returned transpositions within the camera uses four adjacent swaps in either case. The receipt lists their order. The direct contact and the three-hop word on a different path can start together. They restore every relay and change no net link reading since the exchanged charges agree. On replicas with the resulting basis labels the in-place filter passes with probability 1/48. Six independent uniform colours give 1/729. These are separate preparations. An archived charge alone never identifies the colour.

**Release preparation.** Start afresh with the six replacement labels, the two original double-vacancy inputs and every other site vacant. The probe is 47957864. Balance the ten on their tree with the unique edge readings whose outward sums are the given charges. Set the exterior field displacement and magnetic displacement to zero, on the [c4–c5 ground reference](../../../SPEC.md#declared-construction). This isolates the camera sources. In particular, 47957851, 47957859 and 48006053 have archived charges −3,+1,+1 thirds. They are reserved as vacancies for this experiment. No donor or other occupied exterior is silently removed during a trial.

Filter the six colours in place by odd exchange within pairs and alternation of the three pairs. Use the [registered strict writes](../../../electric.py). For each of four collar records, after the probe reads upper (N) or lower (P), the exceptional weak label has amplitudes proportional to (0,1,−1) on A,B,C. Here exceptional means identical to the probe. Compare idle with transposition of the outer weak labels A and C and retain the even port. Up to sign the remaining amplitudes are (−1,2,−1). Then apply the [three alternating projections](../../row_12/three_regions/README.md), one per triple. The overall success probability for each probe class is (1/48)(1/2)(3/4)(1/27) = **1/3456**. No further success selection enters either test. Every transposition on the tree returns its intermediate labels. With face action parked, charge conservation on a tree fixes the electric translation for each final word. Two paths giving the same labels leave the same field and no route marker. A coherent detector, phase reference, collar handling and scheduling are supplied.

## What the centre reads

B is the only triple touching both others. Owner 1553016904 (row 47957857) uniquely minimizes both the largest and the summed contact distance inside the nine. Fix that origin before reading charge. Each owner compares signed outward sums, with reciprocal peers. On fresh copies compare the mean in each shell of the induced nine-owner tree. One unit of distance here means an enrolled contact.

| Class | Mean charges of A, B, C in e | Shells 0, 1, 2, 3 in e on I | Shells on II |
| --- | --- | --- | --- |
| N | −1/6, +1/3, −1/6 | +1/9, +1/6, −1/9, −1/6 | +1/9, +2/9, −1/9, −2/9 |
| P | +1/2, 0, +1/2 | 0, +1/6, +1/3, +1/2 | 0, 0, +1/3, +2/3 |

The exceptional group probabilities are (1,4,1)/6. Its weak location and those of the other two groups are each uniform. The 81 assignments predict all the means above. Ordinary quiet service and the divergence-preserving field step keep them. Replacing the A–C comparison by A–B favours C and changes the neutral middle to −1/6. Storing the exceptional group leaves the original charges intact and caps the score at six. The choice of comparison matters. An independent mechanism selecting the profile in the released population is open.

## What holds after release

On separate continuing copies remove all preparation controls. Take zero, one or two forward field records per participating observer, aligned by c3 and c6. Then compare idle with every returned transposition among the nine at two pointer angles, with the field parked for these terminal operations. Resolve the *final* word before taking the length of the two sign differences. Sum the lengths for the six within-triple weak-colour swaps and the two exchanges of opposite weak labels at each assignment. For a colour-weak swap the triplet sign permutation maps the 48 colour terms bijectively between the two final supports. For a weak-weak swap the two opposite exceptional locations exchange. All eight therefore contribute. There is no required measurement of the unobserved intermediate history.

Use the [weighted inequality](../return_threshold/PROOF.md#independent-fragments) with fixed weights (1,1/2,1) by exceptional group. Multiply each term by both endpoint weights and normalize by the mean squared weight. This gives equal weight 1/81 per directed neighbour before field losses. The [split argument](../../row_13/uniform_source/Nine.lean) still bounds every mixture of independent fragments respecting the inventory by seven. The unweighted comparison is retained alongside it.

| Class | Unweighted after one | Unweighted after two | Weighted after one | Weighted after two |
| --- | ---: | ---: | ---: | ---: |
| I N | 7.3981 | 6.9221 | 7.6842 | 7.1309 |
| I P | 7.4553 | 7.0820 | 7.7506 | 7.3182 |
| II N | 7.3913 | 6.9071 | 7.6633 | 7.0820 |
| II P | 7.4384 | 7.0410 | 7.7298 | 7.2696 |

All entries are lower bounds rounded down. The two neutral unweighted bounds at the second record are inconclusive. Zero wait gives 23/3 and 8 respectively. Total error strictly below 0.082 in the final weighted scores preserves the separation from seven, with the inventory exact. No sampling precision is claimed.

**Why a local survey suffices.** The [displaced-packet calculation](../../row_13/persistent_comparison/README.md#why-the-bounds-hold-for-every-recorded-wait) gives the negative log visibility per unit squared transverse displacement at eigenvalue λ as (1−cos nθ)/(36ω), with cos θ = 1−λ/18 and ω² = λ(1−λ/36). At n=1 this is λ/(648ω), at n=2 it is ω/162. Both increase up to the [universal bound](../../../../../../Lean/Screen/AreaWeightedFaceStep.lean) λ=9. They are at most 0.005346 and 0.016038. A swap whose charge contrast is d writes a path of length L with squared norm d²L. For any trial voltage V vanishing on the unknown boundary, its gradient is orthogonal to the moving modes and has inner product d(Vᵢ−Vⱼ) with the path. Subtract at least d²(Vᵢ−Vⱼ)²/‖grad V‖² by Cauchy. The code finds trial voltages by a sparse solve, rounds to integers and verifies the quotient on actual edges using integers, rounding the improvement down. No optimality, continuation or Level 1 mode gap enters. A degree-15 Taylor lower bound on exp(−loss) gives the contact receipts.

## The separation that preserves the joint signal

[The split test](separation.py) uses **fresh copies immediately at release**, with the field parked. Price the change in the registered field work above vacuum before any terminal analysis. The initial costs, including the exterior probe, are 10/9 for N and 13/6 or 113/54 for P. A fixed disjoint matching, holding the probe and disconnecting the nine, costs at least 5/54 for N and 7/108 for P in mean. The 909 and 1,133 matchings exhaust the two layouts, ignoring exchanges solely between vacant sites. A single booking attains each minimum.

Give the observer at x = 47957863 a binary pointer for whether x reads +1 third. The pointer amplitudes for a correct and incorrect response are 3/√10 and 1/√10. Keep only this answer, with no sharp copy elsewhere. Record both outcomes. The observer now uses the following rule in both layouts and both charge classes.

* **Yes.** Move x to vacancy 47957851.
* **No.** Exchange x and 47957858. In parallel move the third member of A to a vacancy, 47957860→47957859 on I or 48006047→48006053 on II.

Both choices leave a disconnected set. Record whose stock went where from the known permutation. Read the terminal contrasts in those transported groups by conjugating each comparison with the known inverse and forward bookings on both arms. No work of this diagnostic is credited to the exit. With no intervening field step the common permutations cancel in the overlaps.

| Answer | Probability | N mean change | P mean change | Weighted score |
| --- | ---: | ---: | ---: | ---: |
| Yes | 19/30 | +17/228 | +13/228 | 144/19 |
| No | 11/30 | −23/132 | −43/132 | 80/11 |
| Both retained | 1 | −1/60 | −1/12 | 112/15 |

For x,y,z the three signed charges on A in listed order and p=0 or 1, the initial x→y reading is x−3p. The exterior currents vanish. The two costs in units of 1/18 are x² and (y−3p)²−(x−3p)²+z². Average over all three weak positions and the measured weak charge frequencies. With a symmetric pointer of accuracy (1+b)/2 the means are (19−26b)/108 and (7−20b)/108. The answer changes across 108 of 648 directed exchanges. Their overlaps acquire the factor √(1−b²), giving score (20+4√(1−b²))/3. Thus **19/26 < b < √15/4** suffices for both negative means and a retained score above seven. The [Lean check](Camera.lean) verifies that implication. The choice b=4/5 came from an exploratory search.

A sharp record followed by classical errors prints the same answer rates and prices. The missing overlaps give only 20/3. A random selector with the same frequencies but no charge dependence costs positive work. Individual sharp-input routes can require as much as 1/2 for N and 11/6 for P. This result leaves a peak budget, a cost of control and a subsequent lifetime as separate questions. The [other split test](../../row_13/coherent_exit/README.md) has different preparations and a per-history cap.

**Standing.** These comparisons establish a finite coexistence of the profile and shared signal on an unmonitored preparation. They show why neither alone identifies a bound physical baryon. The work ledger includes a return interaction and lacks an independent free rest standard. No mass ordering, absolute mass, momentum calibration, autonomous source, long-time stability or change of grade follows.

## Reproduce

From the research repository root with Python, SciPy, NumPy and NetworkX, run the camera verification with the mounted release, then the offline checks.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave
python3 -B -m "$m.row_13.contrast_floor.camera.measure" --archive "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations"
python3 -B -m "$m.row_14.camera_release.measure"
python3 -B -m "$m.row_14.camera_release.separation"
python3 -B -m unittest "$m.row_14.camera_release.test_camera"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_14/camera_release/Camera.lean)
~~~
