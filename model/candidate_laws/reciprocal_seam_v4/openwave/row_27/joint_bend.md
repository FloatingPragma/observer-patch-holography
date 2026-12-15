# Does the shorter last step survive when both ends report?

**No.** The two ends of 483–480 give different bearings. Keeping both reports gives five unit steps. Their mean gave a shorter last step. On the same measured colour change, the two-report assignment predicts a new component of the impulse at 483. The test below checks that prediction against the exchange action. A physical support responding to it remains to be identified.

[Archive and action checks](test_joint_bend.py) · [Mean chart](folded_guide.md) · [Matched pulse](../row_26/bend_action.md) · [Five-stop rates](../row_26/bend_action.json)

## 2a · Keep the two responses separate

Use the Level 4 follow-up on 288–291–290–481–483–480, numbered 0 to 5, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The archive supplies enrolled ports. On calibration copies take the [signed differences of pass frequencies](../row_26/triangle_area.md) on all twelve settings at each port. Divide the twelve entries by two to represent a unit vector nₚ. The squared Gram matrix equals four times the Gram matrix, so this representation reproduces the calibrated dot products. The preparations and pilot alignment are supplied.

Label the reports by the parity of the guide index 0…5, even first. For a directed crossing take the outgoing port vector and negate the receiving port vector. Put each in its own team's slot. Reversing the crossing negates both. Write U=n₁, V=n₀ with U·V=c=1/√5. The checks use n₂=−U and n₃=−V.

| Link | Ports | Even report | Odd report |
|---|---|---|---|
| 01 | 1,2 | U | U |
| 12 | 1,2 | U | U |
| 23 | 0,3 | V | V |
| 34 | 2,1 | −U | −U |
| 45 | 2,0 | −U | −V |

The first and last steps have dot product −1 at the even ends and −c at the odd ends. No isometry can identify these records with one another on the whole guide.

## 2b · A different possible calibration

Take the ordered pair (s,t)/√2 in a direct sum of the two report spaces. This length is the root mean square of the two lengths. There is a conditional uniqueness test. Among quadratic forms invariant under a common rotation and interchange of teams, write the squared length as f(|s|²+|t|²)+2g s·t. Calibrating the first step to one requires 2f+2g=1. Requiring the final step to have the same length requires 2f+2cg=1. Hence f=1/2 and g=0. The [time and stress calibration](../row_26/steady_strain.md) motivates equal lengths with a common duration. The raw counts alone do not require them.

Let a²=(1+c)/2, b²=(1−c)/2 with both positive. In each report space use x along U+V and y along V−U. Project the joint vector on shared x, shared y and the even-minus-odd y direction. These axes carry the entire joint report on this path. In order the steps d are

    (a,−b,0), (a,−b,0), (a,b,0), (−a,b,0), (−a,0,b).

Thus 480 is at (a,0,b) relative to 288. Interchanging teams flips the last coordinate. Deleting it gives the earlier [mean coordinates](folded_guide.md) on the guide. At error ε per raw pass frequency the normalized vector error is at most √12 ε in either prescription. Even ε=.02 separates the two ideal last lengths 1 and a≈.85065 under these calibrations.

The reports on 288→480 and 480→483 are (V,U) and (U,V) before normalization. Their joint lengths are one and their cosine c. The [five- and one-record arrivals](folded_guide.md) persist. The vectors 291→483 and 290→481 still coincide, with different first arrival counts. A timing rule depending only on displacement and identical registration delays still fails.

## 2a and 2b · Predict the held impulse from the same action

Keep equal charges and the exterior fixed. Count continuing records including waits. B serves 01,23,45 then A serves 12,34, alternating. On fresh copies compare the two [matched marker preparations](../row_26/bend_action.md) with B first. The sign convention is plus less minus. At t=0,1,2,3,4 the score change is 1/2 at site t+1 alone. The current contrast δJ is 1/2 successively on 12,23,34,45. The phase control gives zero throughout.

For equal duration one and momentum equal to the first energy moment change, the [link balance](../row_26/bend_action.md#1--an-exact-staggered-balance) gives Pₑ=dₑJₑ. Write Tⱼ=qⱼ−pⱼ(previous)−pⱼ(current) using the active odd rates, zero on a wait. At each stop the change in total momentum is the sum of the required support impulses Rⱼ=(d_right−d_left)Tⱼ. The active price derivative and the independently read currents give

| Stop | Holder | δT | Required δR on the material |
|---|---|---:|---|
| 1 | 290 | 1/2 | (0,b,0) |
| 2 | 481 | 1/2 | (−a,0,0) |
| 3 | 483 | 1/2 | (0,−b/2,b/2) |

Hold the two adjacent midpoints fixed and vary 483 by one unit along the direction of the report difference. The [virtual work calculation](../row_26/bend_action.md#one-finite-action-for-virtual-displacements) predicts **b/2 ≈ .262866** in score units, times π/8 for the exchange phase derivative. The test evaluates it with active contact matches through t=9 and verifies the same component from the independent isolated comparisons. At fixed pilot calibration a match error ε costs at most 44bε in that active comparison. The mean chart discards the difference channel. On the joint chart the inverse-length coefficient d/|d|² agrees with d on **all five** steps. The previous last-link disagreement therefore tests the choice of ruler.

**Speed.** The signed pulse's last displacement per count changes from a to one. The actual positive plus and minus score distributions have last-visit centroid speeds .157253 and .413479 in joint units per count. No inference of material travel at unit speed follows from the contrast.

In fact every positive score distribution of the unchanged guide with total Q>0 has joint centroid speed **at most √(2/3)** per visit. Here is a bound allowing any |dₑ|≤1. Purify the preparation, including any spectators, to a unit vector ψ. For either end j of each inactive link e, write xⱼ=qⱼ−pⱼ=2‖Pₑ Uⱼ ψ‖² with Pₑ now the odd projector, Uⱼ the active turn or identity on a wait. Set D=Σⱼpⱼ and sum over inactive links to form B=Σ(√x_L−√x_R)². Then

    B ≤ 2 Σ ‖(U_L−U_R)ψ‖² ≤ 4D.

The two active projectors are disjoint and commute. Their squared difference is bounded by their sum, and the turn coefficient has squared magnitude two. Each holder faces at most one inactive link. Since Jₑ=x_L−x_R there, Cauchy's inequality gives

    |Σ dₑJₑ|² ≤ (Σ |Jₑ|)² ≤ B[2(Q−D)−B] ≤ B(2Q−3B/2) ≤ 2Q²/3.

The [sharper index bounds](../row_26/signal_speed.md) concern a different first moment. Neither comparison sets the speed of light.

## Scope of the third coordinate

The third coordinate here measures disagreement between the two y readings. It is separate from the height in the [whole component survey](../row_26/slab.md). The [two-height profile](../row_26/survey_kernel.md) uses the mean survey. Its heights, supporting planes and volume assumptions cannot be inherited by this joint chart. The response to a real transverse strain remains open.

**Can the teams choose signs only where the reports differ?** Yes. In observer 0's Level 4 component the 1,672 unequal contacts on 3,284 incident holders form a forest. Each tree can alternate independently. In particular 483–480 is a tree by itself. All five guide links are bridges even in the full component, so no return circuit fixes their signs.

**Do the resulting displacements close around circuits?** The enrolled circuit 320–128–1536–3968–1344–320 has ports (1,2), (0,3), (10,8), (2,1), (3,0). Its odd length rules out alternating on every link. More decisively, the four equal reports U,V,−U,−V cancel on both teams. The remaining step (n₁₀,−n₈) contributes a unit joint displacement in either order. The mean part has norm a and the difference part norm b. Even choosing signs separately on every edge cannot give additive positions in a single fixed frame. Any closing assignment must change at least one joint step by 1/5 or more, by the triangle inequality. This leaves local charts, frame transport and surveys that correct loop errors open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_joint_bend"
~~~
