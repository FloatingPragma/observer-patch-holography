# How much does it cost to separate a neutral nine?

On the complete Level 1 sphere **the least mean electric work with all nine connected is lower than the least possible mean for disconnected copies with the same pair charge readings**. For the equal minority weights the difference is 0.016112438039. The condition on the readings matters. A separated copy with the very same single-region statistics can cost 0.548100501011, less than the connected minimum under the joint constraint.

[Design](DESIGN.md) · [Exact readings](readings.json) · [Placement calculation](measure.py) · [Second calculation](verify.py) · [Cutoff inequalities](Placement.lean) · [Positive sector](../charged_floor/DESIGN.md) · [Actual release](../uniform_release/DESIGN.md)

## Comparison

The external probe reads upper and has zero charge. It can sit at any of the other 71 positions. Every region has two colours and one weak label. The upper weak label in the core belongs to just one of A, B and C. In each group the weak position ranges over three sites. The 27 choices have equal probabilities at each minority assignment. Apply the [even weak comparison](../weak_partner_binding/README.md) or the [cyclic comparison](../uniform_source/DESIGN.md) with the [three regional filters](../../row_12/three_regions/README.md). The resulting upper-group weights are respectively proportional to (4,1,1) or (1,1,1). They are inputs to this placement calculation. No phase or material exchange energy is used.

| Relative weights | Minimum connected | Minimum disconnected | Difference |
| --- | ---: | ---: | ---: |
| 1, 1, 1 | 0.580543194411 | 0.596655632450 | 0.016112438039 |
| 4, 1, 1 | 0.559036276005 | 0.572703244088 | 0.013666968082 |

The equal connected groups are (6,20,9), (10,11,36), (37,39,78) with probe 7. Their nine owners form one connected component using enrolled seams among themselves. The cheapest disconnected groups include (9,37,78), (6,7,20), (10,36,74). The final three sites there are separated from the other six. A group itself can span arbitrary addresses. The comparison tests connectivity of the nine. It counts neither the outside probe nor intermediate holders of a returned exchange as members.

Every owner sums signed facing readings on its own seams. Peers compare opposite signs. Each of the 81 sharp assignments on every reported extremum passed the check at all 80 owners. Each gave +2, −1, −1 in some order in raw thirds, zero across the nine and no charge outside. Electric work sums the 105 squared seam readings once each and divides by 18. The [registered field inequality](../released_field/README.md) gives the least work compatible with each assignment even after allowing every transverse field and magnetic face readings. A potential gradient and zero magnetic reading attain it and remain stationary under free field comparisons. In the displaced-vacuum comparison subtract the common transverse vacuum. Preparing the minimizing field is a separate operation. The receiver must compare **its own** energy with the disconnected minimum, including any measured excess over the connected minimum.

## What must still be measured at separation

Write $q_i$ for a site's outward sum in raw thirds. The grounded inverse $G$ of the incidence Laplacian has a zero reference row and column. Put $R_{ij}=G_{ii}+G_{jj}-2G_{ij}$. Each assignment has total zero, so its least work is

$$
q^T G q/18=-\sum_{i<j}R_{ij}q_i q_j/18 .
$$

This identity uses the signed currents. The square of the **mean** current would miss the position fluctuations. On each fixed footprint only the 36 off-diagonal pair moments $\mathbb E[q_i q_j]$ are required. The 81 assignments above supply one way to establish them. A mixture over disconnected geometries also obeys the bound when the moments hold conditional on each labelled footprint. Averaging the moments over different placements without that condition is insufficient. If each measured moment differs from its required value by at most 0.001, the worst loss is $36(0.001)\max R/18<0.011550$. This leaves over 0.00456 of the equal-weight margin against the exact connected minimum. This is a deterministic tolerance, without an assumed sample size.

Let $a,b,c$ be the sums of the three internal resistances of A, B and C, and $ab,ac,bc$ the sums over the nine cross pairs in each case. For upper-group probabilities $p_i$, two sites in the same group have mean product $2p_i-5/3$. In two different groups it is $[1-3(p_i+p_j)]/9$. The terms of the mean are therefore

* $(9a+9b+9c+ab+ac+bc)/162$ for equal weights.
* $(2a+8b+8c+ab+ac)/108$ for the even outcome.

Every coefficient is nonnegative. The program checks the moment coefficients directly from the charge words.

## Complete search and cross-check

There are 82,160 possible triples. Three labelled disjoint triples give 389,592,499,296,000 choices before using symmetry. The search first rounds each resistance **down** in units of $10^{-8}$. It uses the same floor for the scaled cutoff on the numerator. The cutoffs correspond to work 0.61 and 0.58 respectively. Both connected and disconnected witnesses lie below each chosen cutoff for their comparison.

For each possible intermediate vertex the checker verifies the triangle inequality on these integers with one unit of slack. Summing three such inequalities at each of the six outside sites gives $ab+ac\ge3a-9$. Every cross sum also exceeds or equals nine times the smallest off-diagonal entry. Apply these bounds together with the least triple price to eliminate unaffordable A choices and unaffordable single triples. For equal weights order A first by its internal sum, breaking ties by rank. At each A, score each other eligible triple B as its weighted internal sum plus $ab$. Sort by that score. Keep every ordered pair of remaining distinct ranks whose total fits after reserving the minimum remaining cross cost. Check the disjointness and actual cross cost, then refine all survivors with the exact rational inverse. The two searches retained 235 and 85 complete candidates respectively. [Lean](Placement.lean) proves the integer exclusions and transport of a supplied error bound. The enumeration itself is executable Python.

A second implementation grounds the last owner, constructs and verifies the inverse afresh and uses unrounded integers. For each A it prices the six cheapest distinct remaining sites by their summed resistance into A. It tries all pairs of eligible triples, without the triangle cutoff. At the recorded disconnected threshold it checks 42 equal and 26 even complete placements and recovers both minima in each comparison. This cross-check shares the graph reader and the mean-work identity.

## Controls and scope

On the disconnected minimum for equal weights, choose one of the zero-based within-group index lists (0,2,2), (1,0,0), (2,1,1) with probability one third. Keep the minority independent of that choice. Each individual weak position is still uniform, yet its correlation with the other positions reduces the mean to 0.548100501011. For the even outcome the corresponding control gives 0.528609835793. These copies need not pass the coherent return tests.

Alternatively read only the upper region on the equal connected preparation. Depending on whether that was A, B or C, move 6 to 33, 10 to 77 or 78 to 4. Keeping all weak positions otherwise unresolved, the mean of the relaxed endpoint work changes by −0.019956558478. Each outcome disconnects the core. The conditioned alternatives now have different pair moments. This test prices separately relaxed endpoints and gives no cost for the path, the measurement or the feedback. The unrestricted [two-star preparation](../released_field/README.md) can go lower still.

These controls delimit a static mean separation price. It is compatible with a lower energy per resolved fragment. Identification of a freely stable neutron needs the claimed breakup channel and its conserved comparisons on the same released source.

From the repository root set ARCHIVE to the observations directory of release 20261203-electric-seams-v1. The Level 1 manifest SHA-256 is af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3.

~~~sh
row=model.candidate_laws.reciprocal_seam.openwave.row_13.neutral_floor
python -B -W error -m "$row.measure" --archive "$ARCHIVE"
python -B -W error -m "$row.verify" --archive "$ARCHIVE"
(cd Lean && lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_13/neutral_floor/Placement.lean)
~~~
