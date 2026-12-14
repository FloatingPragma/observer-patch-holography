# Can the other two holders measure a boundary capacity?

**The pair reveals information about the triple. Its measured edge dimensions fail the entropy test.** Even a much broader family of instruments fails. Freezing a common exterior reader's conditional entropies at the reference gives incompatible area slopes on the first two overlapping triples.

[Replay](area_capacity.py) · [Tests](test_area_capacity.py) · [Joint frequencies](area_capacity.json) · [Two-centre geometry test](overlapping_balls.md)

## 2a · What is actually recoverable

Use [the live Level 4 release](shared_relays.md) on 291–290–481–483–480, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulations with the [supplied common preparation](overlap_reference.md). Hide the fraction t of the uniform comparison. Use fresh copies at release, or after undisturbed complete AB sweeps on the stationary preparations. The launch-only control is used at release.

Resolve the [branch J](live_source.md) of a consecutive triple, S, L or H. On the same copy test the swap sign of the remaining two active colours. These are disjoint comparisons. The middle triple leaves 291 and 480, requiring a joint sign instrument or its statistical reconstruction. No direct contact between those two is assumed.

Conditioned on J, the exterior table is exactly

    (1−qⱼ) Π_even/6 + qⱼ Π_odd/3.

The common rotation average and rotation-invariant branch projectors imply this by the two-colour-factor Schur–Weyl decomposition. Thus **any single-copy measurement of this pair** with no other inputs is a classical channel from its sign. The sign suffices to extract all the information about J. As a held check, the pair instead compares colours in a common random basis chosen from four mutually unbiased bases. The joint branch-and-match probability equals half the joint branch-and-even probability. The tests also recompute the joint frequencies in the two-dimensional plane before averaging.

| Triple | Reference q for S, L, H | Information at t=0 | t=.01 | t=1 |
|---|---|---:|---:|---:|
| 291–290–481 | .300289, .190348, .070864 | .025571 | .024171 | .017663 |
| 290–481–483 | .271317, .222608, .239209 | .001271 | .001146 | .017663 |
| 481–483–480 | .300289, .190348, .070864 | .025571 | .024171 | .017663 |

Information in nats is h(Σ wⱼqⱼ)−Σ wⱼ h(qⱼ), with h binary entropy and w the measured branch weights. Even allowing **free priors** at fixed conditional rows, the middle reference capacity is only .001597. Maximize the gap of h above the chord between the extreme q values, since the intermediate row cannot lower that chord. The actual full-mixture reading exceeds this reference maximum. The launch-only control preserves all the triple marginals and erases middle-branch information on the exterior pair. No reciprocal signal gain enters.

## Separate the edge from the bulk

Try the [finite edge convention](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean) directly on the register retaining J and the exterior colour pair. The central labels are J and sign, with probabilities p from the six bins above. There is no additional bulk label in **this** register. Conditional on the centre the edge is uniform of dimension 6 or 3. Its entropy contribution Z is the mean of log dimension. The central Shannon entropy H(p) belongs to the bulk. This choice differs from resolving all 26 triple labels.

| Triple position | H′(0) | Z′(0) | Change of H+Z at t=1 |
|---|---:|---:|---:|
| Either end | +.369014 | −.058097 | +.109242 |
| Middle | +.196329 | −.039380 | +.072131 |

Thus even with the correct sign of the edge response, a saturated ceiling fails on this register. Keeping only J as centre instead gives nine supported exterior outcomes at every J and no change in the raw count. Allowing unequal weights and recomputing the full conditional entropy of the exterior at each t gives **positive** slopes .189690 and .035723.

## No common fixed conditional entropy calibration

Return to the 26-label bulk with its common slope S′=.09221005 nats per unit fraction. Test a candidate completion weight for each branch. Use the same finite-outcome receiver on either exterior pair, independent of J. Fix its conditional Shannon entropy F(qⱼ) at the reference. Apply those three fixed weights to the varying bulk branch totals. Even the full exterior entropy at the reference gives weight slopes −.023253 and −.001708. The following obstruction covers arbitrary coarse outcomes and randomized channels in this class.

Write F(q)=H((1−q)u+qv) for the receiver's two output distributions u,v. Let dⱼ be the full-minus-reference branch change for j=L,H, both positive. The magnitude with sign reversed of the proposed area slope before a common positive gain is

    B = Σ dⱼ ∫[qⱼ,q_S] F′(q) dq,     W = Σ dⱼ(q_S−qⱼ).

Set z=.222. All middle intervals lie above z, so Bₘ ≤ Wₘ F′(z). For the end region both intervals straddle z. Put g=−F″=Σ(v−u)²/[(1−q)u+qv] omitting impossible outcomes. Then (1−q)g(q) is nonincreasing term by term. Below z this gives g(q)≥.77g(z), and from z to .301 it gives g(q)≤1.12g(z). Therefore

    Bₑ − Wₑ F′(z) ≥ g(z)/2 Σ dⱼ[.77(z−qⱼ)²−1.12(q_S−z)²] ≥ 0.

The exact rational check allows .0001 absolute error per joint bin at **both** endpoints, plus receipt rounding. It verifies the orderings, the positive last sum, Wₑ>.02778 and Wₘ<.00456. If the middle area falls, the end slope magnitude exceeds six times the middle one. For any common positive gain at least one entropy residual slope has magnitude ≥5S′/7, over .0658 at the stated reference. This uses the common bulk slope from the preparation. An observed discrepancy between the bulk slopes would need its own propagation. Separate receivers, side information about J, conditioning on finer internal labels or further interactions with the triple fall outside this bound.

## 2b · What would still be needed

The [matched regional theorem](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L292) uses an independently calibrated change of **proper boundary area** at the same proper volume. A [completion identity](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1016-L1054) supplies an entropy comparison. Attaching a capacity to that area requires a separate geometric implication. Under the [two-centre assumptions](overlapping_balls.md), every fixed score averaged over a single hidden mixture is affine in t and already misses the strictly faster area loss. Neither those geometric assumptions nor the identification of an exterior sign with an area has been established.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.area_capacity"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_area_capacity"
~~~
