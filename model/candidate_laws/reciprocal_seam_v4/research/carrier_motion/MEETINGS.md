# Can two receivers locate a source from the way its colours interact?

**On a connected seven-holder Level 202 trial, yes for four calibrated sources.** B and D recover the same three coordinates from two different groups of colour comparisons. They can also check the assumption that the sender used one of those four pairs. The extra coordinate measures the extent of a pair. A single Euclidean distance for every possible pair fails a test with four named readings.

[Spacetime paper, N.11–N.13](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=129) · [Finite implications](Meetings.lean) · [Archive](meeting_source.json) · [Colour counts](meetings.json) · [Answers by trial](meetcheck.json)

[One marked colour on the same tree](ONE_COLOUR.md) tests what remains of the three directions without a paired source.

## 2a · Which readings are independent?

The [reader](meeting_source.py) checks `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The archive gives the home and settled loads, offers, contact priorities, local port names and first receipts at observer 0, offset 1597151118. The apparatus was selected after inspecting these data. The prepared colour trials are new v4 calculations.

| Holder | Offset | First at observer 0 | Home load | Settled load |
|---|---:|---:|---:|---:|
| A | 1549354427 | 2098 | 1 | 1 |
| B | 1549354425 | 2097 | 1 | 1 |
| C | 1549354378 | 2096 | 0 | 1 |
| D | 1549354381 | 2095 | 2 | 1 |
| E | 1549354383 | 2096 | 1 | 1 |
| F | 1549354430 | 2098 | 1 | 1 |
| G | 1549354373 | 2094 | 1 | 1 |

Choose two colour letters with signs +1 and −1. The sender prepares a fair sign P at a pair of sites by writing a fair sign s at one and Ps at the other. B and D independently do the same with sign Q. All other letters are fair and independent. One hidden preparation is drawn for each trial, independently of the signs. Use the same distribution of preparations for every stopping count. An equivalent experiment uses all 128 launch words equally often and compares the two specified sign products.

Release all seven singles on the registered tree. The only exterior is at G. For charge one in thirds on each occupant supply exterior sum seven at G and the outward readings 3, 4, −1, 6, −1, 1 on BC, CD, DE, DG, BF, AB. These are fixed by the cuts. The priorities 4, 5, 6, 10, 15, 26 give BC, then CD with BF, then DE with AB, then DG. Repeat in this order under the [free comparison](../../SPEC.md#which-clock-and-which-order). No transfer is booked during release. Each observer counts its own continuing writes, including waits. The experiment supplies the matching of records from release, repetition and sufficient horizon. Observer 0's receipt numbers serve only to identify the registration.

On fresh copies stopped at n, B and D compare their two recorded signs and multiply to get Y. Join the trial numbers with P and Q, without revealing the source sites. The averages of PY and PQY give Rₙ and Jₙ. A single letter carries no information about P or Q even conditional on both signs. Reversing every letter leaves the launch products unchanged, reverses each terminal sign and preserves the frequencies. The comparison between the two observers carries the information.

## 2b · Where is the sending pair?

[Independent end ranges](ENDS.md) set the axes from the three slow modes. Use the smaller of the two mean squared assignments for the distance between two pairs, as in [the booked trial](DESTINATIONS.md). At the two ends form axial, transverse and normal readings along U+V−2W, U−V and U+V+W. Take the pair mean in these directions and the positive half-separation along the transverse direction. Reversing the outward axes reverses the three means about the shared B origin and preserves the half-separation. [Both reconstructions](four_sources.py) agree before the release outcomes enter.

Take BD as origin. Measure the axial shift in units of b/√3 and the transverse centre and extent shifts in units of b, with b² = (1+1/√5)/2. Call these three numbers x,y,z. Use the measured height H = √((1−2/√5)/3) between the two holder types separately.

| Relative reading or measured response | AC | AE | CE | FG |
|---|---:|---:|---:|---:|
| x | −1 | −1 | −1 | 2 |
| y | −1 | 0 | 1 | 0 |
| z | 0 | 1 | 0 | 0 |
| 16 R₃ | 1 | 4 | 1 | 0 |
| 32 R₄ | 1 | 4 | 1 | 4 |
| 32 R₅ | 1 | 2 | 2 | 2 |
| 256 J₆ | 4 | 2 | 0 | −7 |
| 512 J₇ | 6 | −7 | 0 | 3 |
| 2048 J₈ | 44 | 54 | 64 | −7 |

**Raw range has an extra component.** The four sources are noncoplanar, with absolute edge determinant 2√3 b³ in common units. Their squared ranges to BD are all one. Their unique circumcentre in three dimensions would have squared radius 4b²/3 = 1−H². The five raw positions therefore require four Euclidean dimensions. Subtracting the independently calibrated H² from the cross-layer squares gives the displayed spatial projection. [Lean](Meetings.lean) proves that correction unique among common changes of the four receiver squares preserving all six source squares. This does not force the interpretation of the layer as internal.

**Two ways to recover the mean position.** With weights a,e,d,g in table order, x = 3g−1, y = d−a, z = e. The early readings give g = 8R₄−4R₃, e = (16R₃+g−1)/3, a = 2−32R₅ and d by normalization. Predict the later joint responses without feeding any of them to this reconstruction.

    256 J₆ = 2 − 2y − 9g
    512 J₇ = 3 − 3y − 10z
    2048 J₈ = 54 + 10y − 61g

Conversely these last three equations alone determine x,y,z and all four weights. For example weights proportional to 1,2,5,3 give (7/88,13/176,21/352) early and (−13/2816,1/5632,41/2048) late. Each yields (−2/11,4/11,2/11). With the calibration fixed, absolute error ε on each moment changes each scaled coordinate by at most 161ε. This is an error bound on a comparison of ensembles. One stop on one trial does not locate the source.

**A discriminating control.** Compare AE with an equal mixture of AC and CE. Both mean centres coincide. J₆ and J₈ agree. J₇ changes from −7/512 to 3/512. With error less than 5/512 per estimate these results are separated. A receiver seeing only one of the two terminal letters cannot distinguish them. Recording colours after each visit erases the joint response. In any permutation of the seven letters chosen independently of their signs, the product PQ contains four different fair signs and Y only two. Some sign remains unpaired, so the joint mean is zero. [All 5,040 permutations](test_meetings.py) pass this null test. The exclusion is restricted to that class.

## 2b · Can the receivers test the four-source restriction?

Allow any two of A,C,E,F,G to carry P, with the same sign and clock protocol. [The ten-source calculation](all_sources.py) reads R₂ through R₇ and J₅ through J₇. With normalization, the integer matrix in [N.13](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=132) has determinant −104,697,856. These readings identify all ten weights. The six pairs outside the first four have unequal axial positions. Thus the receivers can test for such a contribution. With fixed calibration the error in each weight is at most 3341ε. A small admixture may be unresolved.

[Two explicit mixtures](meetcheck.json) with denominator 271 have identical conditional terminal letter frequencies through six. Both seventh comparisons distinguish them. [The independent check](test_all_sources.py) counts all four outcomes for every choice of P,Q. For weights proportional to 1 through 10 in the displayed matrix order, the inversion predicts R₈ = 921/28160 and J₈ = 49/5120. Direct counting at eight agrees. These tests reuse one transition law. They check an implication on the prepared tree, without claiming statistical independence of the model calculations.

**Limits of the distance.** Each additional pair has axial half-separation √3 b/2. Its squared distances to the four aligned references all exceed the projected values by 3b²/4. Subtracting the squared ranges in pairs already fixes the projected point uniquely in three dimensions. No point in that chart can absorb the common excess. Exact Gram elimination and a separate calculation about the centroid check all 848 subsets of size at least four. Nine six-pair subsets admit Euclidean positions in at most three dimensions. None with seven or more do. The original four are maximal under adding a pair, and other choices of chart exist.

For a direct obstruction use units of b². CF has squared distances 2 to AF and EF. Between AF and EF the square is 8, forcing CF to be their midpoint. AC has squares 2 and 4 to those endpoints. Its square to CF should then be 1. The recorded comparison gives 2. This failure in every Euclidean dimension is specific to minimizing over the two assignments separately at each comparison. The alternative of tracking an additional identity needs a record that preserves it.

## 2a and 2b · Other preparations and controls

* **Separate contacts.** In the interior of the [bounded survey](slice.json) 615 enrolled contacts have at least one holder with no other contact. Retain the 599 sharing no site with another of the 615. Of the booked destinations 59 sender pairs and 46 receiver pairs can be prepared on the resulting 68 relevant links. Supply a colour single at each participating site, exterior sums zero at the leaf and two at its partner. Use independent two-holder releases. A product of such releases is an assumption of this test.
* **Prediction from the launch ports.** Position the pairs with the [four reference ranges](DESTINATIONS.md), keeping layer height separately. Apply each locally assigned step in order of transverse position. Unequal axial steps rule out an aligned receiver. Otherwise the mean step moves the centre and half the transverse difference changes the extent. The locator receives no partner names. The local arm assignment is known. Of 2,714 comparisons, 54 have unit raw distance. Both directions predict exactly the 28 responses. They have R₁ = 1/4 and R₂ = 1 since two uninterrupted visits exchange both colours. Thus the displacement per two writes gives the transfer velocity of the sign comparison. Switching the order of the two launch bearings loses 14 responses. Reports 4274 and 330 have the same transverse and axial centre, but only 4274 receives the sign from 5145. The closest other eligible receiver to a predicted arrival differs by more than 1.20 units. J vanishes on these independent arms.
* **A different connected tree.** On 1597140020, 1597140008, 1597140011, 1597140009, 1597140014 the same guide letters A through E refer to different holders. Put exterior sum five at E. Priorities 4,30,15,8 along the path give AB with DE, then CD, then BC. At BD the fifth joint response for AC,AE,CE is respectively 1/32,−1/16,0. For every fixed mixture J₅ = (2R₂−5R₁)/16. This tests a different registered order with no assignment of the same coefficients to other preparations.

## Evidence and scope

[The second calculation](meetings.py) compares the full electric and exchange generator in each conserved inventory with the exact integer tables for all launch words on both trees. The largest probability difference is below 10⁻¹². Directions, charges, range assignment, trial correspondence and preparation are calibrated or supplied. The four-source result establishes a position-dependent interaction between two comparisons in a finite projection. A planar object with internal extent and a four-choice description have the same readings here. A shared interaction law for freely moving localized bodies on extended scales remains open.

From the research root, the first command requires the mounted release and the second the adjacent Collider checkout. The remaining commands use local receipts.

```sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
.venv/bin/python -B -m "$m.meeting_source" --verify
.venv/bin/python -B ../large-defect-collider/science/paired_space/meetings.py --verify
.venv/bin/python -B -m "$m.meetings"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true --pyargs "$m.test_meetings" "$m.test_all_sources"
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam_v4/research/carrier_motion/Meetings.lean)
```
