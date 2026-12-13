# Can a receiver know about a private choice at 10 by its next record?

**The proposed common action predicts a difference sooner than either tested local update can deliver one.** With both contacts kept active, observer 10 chooses a phase. On separate matched preparations, owners 6 and 34 each see a difference exceeding .00029 in their signed electric mean at the first comparison. Their partners read the opposite difference. The two choices leave initial charges, electric readings and mean energy unchanged.

This is a finite consequence of the [proposed continuous action](../local_energy/COMMON.md). Its implementation would need extra causal dependencies if a record update had access only to the previous neighbouring reports, or if a local charge write could propagate through just one inherited face step. The [registered release](../../SPEC.md) does not implement this joint action on circuits.

## The choice and the records

Use the [Level 1 displacement](../joint_field/ACTION.md#reduction-using-the-three-addresses) with compensators at 36, 39 and 74. C places the lower at 10 with vacancies at both tips. For T move it to one tip by the full swap with its +3 electric translation. Keep the same circulation preparation and no extra translation phase. The trial specifies which tip, the contacts and the instrument before the choice.

| T | Oriented receiver | Enrolled paths carrying origin 10 to its endpoints | Shortest face path from the active seam |
|---|---|---|---|
| 11 | 6–20 | 10→11→9→6 and that path extended to 20 | 10–11 → face 7 → 9–37 → face 6 → 6–20 |
| 13 | 34–73 | 10→13→33→35→34 and 10→36→74→75→73 | 10–13 → face 8 → 33–74 → face 16 → 34–73 |

1. Supply the coherent equal superposition of C and T, including their fields. At its release boundary observer 10 privately chooses a phase −i or +i on its lower sector. Up to a common phase this gives (C + iT)/√2 or (C − iT)/√2. A coherent local charge flag, a phase on the flag and its uncomputation suffice. Retain the setting alone. No signal about the choice may be sent in advance or through the trial selection. The phase control and coherent preparation are supplied apparatus.
2. Keep 10–11 and 10–13 active in the same H for either choice. The equal probabilities give identical charge, field and diagonal energy distributions at preparation. The swaps have equal means since the C,T interference is imaginary. Thus both initial mean energies agree. The sender's unitary also leaves the marginal statistics of any initial measurement away from 10 unchanged.
3. Each receiver starts at its own agreed release record and logs its signed electric reading at its next continuing comparison. Only later compare the settings and the two sample means, with no selection by any outcome. The parameter interval [0,1] is the supplied exposure for one matched comparison. If each mean is known to absolute error below .00007, the predicted contrast and a zero contrast have disjoint error intervals. No laboratory precision has been established.

The observers match counts under [c3 and c6](../../../reciprocal_seam/SPEC.md#declared-construction). Each committed record is a tick on its owner's clock. Neither the scheduler nor a common time origin enters. The [journal replay](reach.py) checks actual suppliers and preceding version numbers for the archived home reading at 10. Those receipts verify the route. They carry no new phase choice, and a sealed journal does not generate further clock readings. Applying the same read rule to the fresh comparison is a specified test of availability.

## Which updates could deliver the choice?

* **Neighbour reports.** An update using only each owner's preceding record and those of enrolled neighbours enlarges the dependency set by at most one edge. A fresh local choice at 10 cannot change either first marginal by this route. With the same per-version rule, endpoints 6, 20, 34 and 73 need at least 3, 4, 4 and 4 successive relay levels respectively. This concerns conditional *marginals*. Earlier correlations, including quantum correlations, cannot make a private trace-preserving choice visible outside the backward dependency set.
* **One inherited field step.** The face rule is a different dependency graph. A local electric write can reach every seam sharing a face in one step. Even granting writes on all three seams at 10, no receiver endpoint's incident seam shares such a face. The same zero follows for a local electric exchange interval with the single ensuing magnetic update. Additional writes confined to those source contacts afterwards cannot change the receiver. A separate sensitivity check books the full +3 transfer on the selected contact and then parks matter. Relative to no transfer the directly propagated readings are 0 after one free step and −2/45 after two. Here K has zero entry on the tested pair and K² has entry −2/135.
* **What remains possible.** A causal implementation can allow intermediate dependencies before the terminal reading or record the reading later. Two face steps permit a response on this channel. That fact alone cannot implement the full proposed H. Intermediate *committed* readings advance the relevant observers' clocks and must be counted. Grouping internal operations into one comparison requires an explicit protocol for their order, availability and duration. The clock convention alone does not bound the dependency depth of an added operation. There is no inference here about a speed in reconstructed spacetime.

## Lower bound with both contacts active

Use the translated coordinates of the [common action](../local_energy/COMMON.md#why-both-tips-respond). Let P be occupation of the chosen tip and J = i[H,P]. Its norm is g = π/4. The diagonal field interaction commutes with P. For the reference evolution with freely rotating fields and both bare exchanges, the centre-to-tip and same-tip amplitudes are

    u = (1 − z³)/3,     v = 1/3 + z/2 + z³/6,     z = exp(−igt).

The difference in occupations is −2 Im(conjugate(u) v) = Σₖ sin(kgt)/3 for k = 1, 2, 3. Differentiate to get the reference current difference j₀ = g Σₖ k cos(kgt)/3.

For an initial C column the earlier Duhamel bound on the vector error is .32 t². For T the same diagonal perturbation acting on the free reference column has norm at most 9/16. Indeed the translated free field is the same and the sum of the two reference tip probabilities is at most one. Integration gives error at most 9t/16. The difference of currents for the two signs depends only on the off-diagonal matrix element between the evolved C and T columns. Change one normalized column at a time. Consequently

    Δj ≥ j₀ − 2g (.32 t² + 9t/16),      |Δj_other| ≤ 2g.

For the corresponding electric means the [forced field equation](../joint_field/RANGE.md#a-phase-test-with-disjoint-receivers) gives ΔE = 3 ∫₀¹ Σᵢ Fᵣᵢ(1−t) Δjᵢ(t) dt. The identical initial electric and magnetic means cancel. Write w = t(1−t)(2−t)(3−t)/24. On both selected pairs the rational powers of K through twelve with the geometric remainder give

    .0148 w ≤ F_selected ≤ .0215 w,      |F_other| ≤ .0008 w.

The [calculation](reach.py) splits the integral into 128 rational intervals. On each interval bound the cosine below through degree six by the alternating series, using .785 < g < .786. Bound positive monomials at the left and negative ones at the right. For the resulting lower bound h on Δj integrate w exactly against 3[min(.0148 h, .0215 h) − .0008 × 2 × .786]. The [sum](reach.json) is greater than .00029868 for either preparation. No field occupation cutoff or in-flight measurement enters. An unread record of which address was occupied would erase the interference and give zero contrast.

## Scope and replay

A conserved mean on a continuously available pair of contacts remains a useful energy comparison. This result identifies a cost of assigning it to one local update. It does not supply a conserved binding energy for a changing set of contacts or establish a breakup threshold. The [private colour proof](../row_04/SCOPE.md) on registered equal-charge contacts is unchanged. Neither row moves.

Release `20261203-electric-seams-v1`, Level 1 seed `2026120113`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The mounted archive supplies the wiring. The phase experiment is a prediction. [Checks](test_reach.py) include both exact reference currents by matrix propagation, origin updates, and direct field propagation. From RER, omit `--mounted` for the deposited archive.

    .venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.consensus.reach --mounted
    .venv/bin/python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/consensus/test_reach.py
