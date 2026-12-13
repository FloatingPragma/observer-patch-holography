# What reaches the next holder?

**A vacancy receives a single with probability .999416864 after two comparisons**, averaged over the five equally weighted labels. The receiver and a held reference can test whether the five alternatives retained their relative phases. Including the shared electric link gives a conditional agreement of .999999689 after phase correction. Ignoring that link gives .440131690. The charge record explains the difference.

The [two cell tests](../CANDIDATE.md#select-one-law-for-the-oph-theorem-chain) give distinct answers. The free contact has three distinguishable charge effects including their sum, with no independent port turns. A supplied joint receiver can recover the entire five-level code exactly on a conclusive branch. Bare delivery loses coherence across charges. The test concerns one isolated edge in each of the 60 orientations of the cell. It gives no twelve-current theorem for v4.

[Calculation](cell.py) · [Independent checks](test_cell.py) · [Settled sector](dynamics.py) · [Electric write](../reciprocal_seam/electric.py)

## Source and reference

Two holders A and B count one or two matched contacts after preparation. No one records a label or location in between. A holds one of the three colours, the weak upper or the weak lower, numbered 1 through 5. B holds a vacancy. Their initial shared electric reading is zero. In thirds the five charges q are (1,1,1,0,−3). If A sends the single to B, A reads −q and B reads q. An upper and a vacancy have the same electric reading. Checking B's load resolves that ambiguity.

Use equal coherent amplitudes for the five labels paired with five orthogonal held records. For label i the record Rᵢ consists of the remaining four singles in ascending label order along a chain extending out of A. Include its four electric links. Their outward readings from A along the chain are the first four partial sums of charge in the order i followed by the chain. The last partial sum over all five vanishes. These assignments satisfy Gauss at every holder before and after the exchange. The test constructs this path on 1–0–5–4–2–3 and checks the balanced tree independently.

Only A–B exchanges. Holding the reference outside the active tree is a preparation and instrument assumption. Each arm has its own fixed exterior. The coherent preparation, a common phase across the sectors, access to Rᵢ for the joint test and absence of a second copy of the exterior record are supplied. The code sums the electric price of the four held links. In phase per matched comparison this contributes bᵢ/108 with b = (23,23,23,14,14). An unaccounted holding phase would change the measured contrast. On two comparisons, correcting for the active contact alone yields .992770 joint arrival and agreement instead of .999417.

Use the v4 work convention of six units per unit of phase. The held links contribute 97/90 on average. In separate banks compare the squared electric reading and the sign of the full exchange before resolving arrival. At two comparisons the active electric contribution rises from zero to .133051031 as the exchange contribution falls from 3π/2 to 4.579337950. The mean including the reference is unchanged at 5.790166758. This prices the fixed matching during the wait. Preparing, parking and reading the apparatus lie outside it.

## Complete response on this contact

Allow repeated free comparisons, sharp load and link checks, and decisions based on those reports. Leave the code, reference and link untouched between checks except for the registered contact. The two addresses have equal exchange diagonal g = π/4 and exchange amplitude −g in the generator. The electric diagonal adds zero at A and q²/108 at B. The same coefficients apply to every orientation. Together with the reference contribution, each term depends on the label through q alone.

Thus every such history acts on the code by a function of Q = diag(q). This follows by multiplying the two-address matrices separately on each charge sector. The arrival effects with three distinct link readings at the first count are nonzero multiples of their three charge projectors. Adding all arrivals and the stay effect gives identity. These effects exhaust a three-dimensional commuting space, two directions after removing identity. Even reversible code operations from this menu could only give phases constant on each charge class. There is no freely selectable continuous control. The effect rank does not count independent gates. Sharp individual label detectors, arbitrary boundary processing and a network of simultaneous cell seams fall outside this statement.

**Positive control.** Supply the [oriented single-stock turns](../reciprocal_seam/particles/standard_model/gauge_mass_constraints.py) independently and read all 24 [matched reference probes](../../experiments/joined_seam/current_epoch.py). Their signed slopes are ±tr(BH)/5 for probe B and generator H. The twelve columns have rank 12. Their mean is diag(1/3,1/3,1/3,−1/2,−1/2). Removing it gives rank 11. All 66 signed commutators lie in the span and together have rank 11. Only a ten-dimensional subspace commutes with Q. The other two directions mix weak charges and require a compensating operation if the outward sums are to agree.

For that supplied control the weak axes span the three Pauli directions with squared spin 3/4. Substitution of a spin-one triplet gives 2. For the covering action (z²C,z⁻³D) with C in SU(3), D in SU(2), a kernel element must have C = z⁻²I and D = z³I. Both determinant equations give z⁶ = 1, exactly six possibilities. The tests also replay the [separate Interval Echo positive control](../../experiments/interval_echo_gauge/port_phases/README.md) with Gram determinant 1 modulo 41. Neither supplied action follows from free exchanges on the tree.

## Does the original code arrive?

For label i let r = q²/216 and w² = g² + r². At n comparisons the amplitude for arrival with its correct link is

    aᵢ = exp(−in(g + r + bᵢ/108)) i g sin(nw)/w.

In the same phase convention the stay amplitude replaces the final factor by cos(nw) + i r sin(nw)/w. The two probabilities sum to one on each input. No stock changes label or leaves the five-level alphabet. For nonzero q the arrival probability is bounded by g²/w² < 1 at every wait. Counting only arrivals hides this failure.

Read B's load without resolving the label. For the joint test include the link in the receiver's logical basis |i,−qᵢ⟩. Compare it with Rᵢ by projection onto their normalized equal sum after diagonal phase correction. This is a supplied coherent comparison within the balanced inventory. Tracing the link instead multiplies each i,j entry by the indicator qᵢ = qⱼ. The probabilities of both arriving and passing, first with the link and then without, are

    (Σᵢ |aᵢ|)²/25,       Σ_q (Σ_{i in q} |aᵢ|)²/25.

Divide by Σᵢ |aᵢ|²/5 for conditional agreement. The second expression also bounds any trace-preserving receiver on B alone, leaving the reference untouched. With receiver Kraus matrices Kₖ each charge block contributes the squared length of the sum of vectors aᵢ (Kₖ[i,i])ₖ divided by 25. Each diagonal vector has length at most one by completeness. Phase correction reaches the bound. A copied charge record has the same effect as discarding the link.

| Matched comparisons | Arrival | Joint test given arrival | Link ignored given arrival | Exact recovery | Arrived but refused | Stayed at A |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | .499937378 | .999999986 | .440028272 | .499698076 | .000239302 | .500062622 |
| 2 | .999416864 | .999999689 | .440131690 | .997188556 | .002228307 | .000583136 |

**Exact recovery** uses an additional supplied filter on the receiver with the link. Set p = minᵢ |aᵢ|² and multiply each arrival amplitude by √p/aᵢ on success. These factors have magnitude at most one. The complement has diagonal magnitudes √(1−p/|aᵢ|²). The successful map is √p times the code embedding, so it intertwines every matrix unit and keeps any reference. No input-independent exact recovery using arrivals alone can exceed the least arrival probability. Without the link the same filter gives only 11/25 agreement. A complete copy of the label reduces that to 1/5. A fixed replacement independent of the reference gives 1/25. A detector can therefore distinguish loss of coherence from replacement even when every label frequency agrees.

These are calculated probabilities on a finite construction, with no sampled archive or laboratory data. Rank and reconstruction checks use absolute tolerance 10⁻¹¹. The tests compare the complex amplitudes against the independent two-address formula and construct the receiver with an explicit three-outcome electric register. Run from the research root.

    m=model.candidate_laws.reciprocal_seam_v4
    .venv/bin/python -B -W error -m "$m.cell"
    .venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true --pyargs "$m.test_cell"
