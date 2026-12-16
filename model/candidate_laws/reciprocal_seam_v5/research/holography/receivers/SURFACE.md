# Reconstructing the shared reports from local comparisons

[Deriving the shared set](PREFIX.md) · [Plan](SURFACE_PLAN.md) · [Archive](../../../cloud/RESULTS.md) · [Evidence](surface.json) · [Algorithm](surface.cpp) · [Inside-out coordinates](README.md) · [Independent contact test](LOCALITY.md)

**2b · Scope.** Start with the measured intersection U of the seven Level 202 receiver lists, 152,773,440 origins. Fix the receiver identities. Their local records can be matched to one another. We ask whether the records of homes on the surface suffice to reconstruct the seven versions and supplier ports when the interior arrival reports are withheld. The surface is the operational network of three ordered gateways at each home. The boundary of U in this network is a different object from the sphere of an observer's reconstructed bearings.

The [Level 202 v5 manifest](../../../cloud/receipts/level202-r13952/manifest.json) has SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. Read the names as offsets. The [input check](stock.json) verifies that each issued load is obtainable from the opening load of the originating home. It independently reads the sharp visit archive once and discards the internal label after projecting it to load. The seven lists agree on 21,818,714 vacancies, 109,125,040 single loads and 21,829,686 double loads. They report the home readings before primary exchanges.

## Can anonymous comparisons identify every home?

**2a · Detector.** At a home record the initial load and three ordered slots. On a slot record no service or, when a service occurs, the signed current and the slot at the opposite end. Mark an exit from U instead of supplying an exterior history. Both endpoints must agree on each in-domain pairing and report opposite changes. The [independent reader](audit/mount.json) also checked membership and the recorded reverse slot. There are 201,848,905 attended internal links and 39,506 attended exits.

Call this root report $W_0(x)$. Given $W_j$, append the three ordered neighbours' $W_j$ reports to the current report to obtain $W_{j+1}$. An absent neighbour contributes a fixed empty answer. Equal comparisons share a code. No key, coordinates, launch versions, supplier ports from the seven histories or global ordering enter the comparison. A round indicates how many adjacent records have been compared. It measures no elapsed time and assumes access to these matched comparisons.

**Proposition.** Suppose the $W_h$ reports distinguish every member of a finite domain. Then the unordered collection of all $W_{h+1}$ reports determines its entire ordered contact network with the given local observations, up to relabeling.

**Proof.** Take the leading $W_h$ report in each $W_{h+1}$ as the name of that home. Each nonempty neighbouring $W_h$ in slot $s$ has exactly one matching leading report. Join that slot to its match. The matched endpoint and reverse slot are unique and the signed changes cancel. This recovers all the recorded contacts and no others. Any compatible labeling has exactly the same joins. The extra comparison is sufficient for the joins. Minimality of that extra comparison is not assumed.

**Full comparison.** The [replay](surface.py) uses compact identifiers for equal words. Each lookup compares the complete four-entry tuple of the previous identifier and three ordered peer identifiers on any hash collision. Singleton classes stay separate. No random collision bound enters the count.

| Neighbour depth | Distinct reports | Homes individually resolved | Largest equal class |
|---:|---:|---:|---:|
| 0 | 3,486 | 695 | 13,327,776 |
| 1 | 9,249,818 | 5,098,121 | 1,586,632 |
| 2 | 119,843,281 | 112,671,678 | 37,884 |
| 3 | 150,785,138 | 150,167,388 | 2,904 |
| 4 | 152,647,416 | 152,595,486 | 238 |
| 5 | 152,766,909 | 152,763,131 | 21 |
| 6 | 152,773,220 | 152,773,039 | 6 |
| 7 | 152,773,434 | 152,773,428 | 2 |
| 8 | 152,773,439 | 152,773,438 | 2 |
| 9 | 152,773,440 | 152,773,440 | 1 |

Hence nine is the first separating depth **for this comparison on this one release**. Depth ten suffices to reconstruct the network. The array indices implement a join between the reports that two participants in a service actually exchange. Erasing the identifiers presupposes that local pairing. A bag of unrelated individual load and current readings would not supply those comparisons. U was selected from the known overlap. This is a test conditional on membership. The [full-prefix experiment](PREFIX.md) recovers that membership separately.

### A faster recognition test if the seven reports are available

For comparison, start from the seven reported versions, seven ingress slots, common load and the three oriented currents. Add the return slots either from the start or only after comparing neighbouring records. The second experiment uses information withheld in the surface-only test.

| Neighbour depth | Individually resolved without return slots | With return slots |
|---:|---:|---:|
| 0 | 95,013,998 | 113,689,160 |
| 1 | 146,979,535 | 149,117,316 |
| 2 | 152,682,430 | 152,737,910 |
| 3 | 152,747,729 | 152,773,043 |
| 4 | 152,748,362 | 152,773,436 |
| 5 | 152,748,366 | 152,773,440 |

[Without return slots](identity.json), the next round makes no split. A stable partition stays stable under the same comparison by induction. There are 12,537 unresolved pairs. Of these 12,454 share a peer that distinguishes them immediately by its return slot. The two keys 1360009798 and 1360009807 use the same slot 2 towards 1360009804. Their common peer compares slots 0 and 1. [Lean](ReturnSlot.lean) proves this distinction and its propagation from any recognized peer.

[With the reciprocal slot](early.json) the fifth round separates all remaining pairs. [Independent witness](audit/walks.json) · [Separate shell count](audit/shell.json). The fifth comparison along slots (2,1,2,0,0) separates 1538022505 and 1538258025 by a current of −1 versus 0. This result is about recognizing a home in a frozen release. A moving excitation can change its home. Tracking it needs custody and a separate persistence test.

## Withholding the arrival histories

The field compared for receiver o assigns to each name x its first version and its ingress slot **at o**. The home marker occurs at zero only. Fix the active comparisons in U and the 26,745 members with an active slot leaving U. Supply first versions and slots only on this interface for the boundary experiment.

**Theorem.** Inside U a receiver's version is the least of the following path costs. Start at the receiver with cost zero or at an interface name with its recorded cost. Continue inside U with unit cost on each registered contact. For a shortest continuation retain the lowest first slot at the receiver. A route from a boundary report inherits that report's slot. A route starting from the receiver takes the first slot of that route.

**Proof.** Any such continuation is a walk in the original comparison network, so it cannot beat the registered minimum. Cut a realizing path at its last entry into U. Its prefix already attains the first version at that interface name. If that prefix's slot can be lowered at the same cost, replacing the prefix lowers the full answer too. Hence an optimal continuation exists for both version and slot. This covers the possibility of multiple exits and re-entries. The local induction and admissible reading conditions are in [the interface proof](interface/Interface.lean).

**Minimum measured imports for this rule.** A nonreceiver location with no in-domain neighbour one version earlier cannot be generated by another in-domain location. Supply all such minima. Following earlier predecessors now recovers every version. For the joint answer, also require that an earlier neighbour passes on the same winning slot, or contributes the direct slot when the neighbour is the receiver. These seed choices use the measured solution and therefore give a retrospective minimum. The test on all 26,745 interface locations selects them from contact membership before reading their answers.

| Receiver | Version errors with no interface | Of these, strictly interior | Largest delay | Minimal positive imports | Errors with interface |
|---|---:|---:|---:|---:|---:|
| C | 759 | 191 | 14 | 497 | 0 |
| Each A | 759 | 191 | 14 | 497 | 0 |
| Each of B, B⁻ and B⁺ | 0 | 0 | 0 | 0 | 0 |

The [results](surface.json) show zero port errors in both experiments. The minima counts for times alone and the joint counts coincide. With the measured interface, all **1,069,226,865 interior version and slot pairs** agree, including the seven known home markers. The minimum count is per receiver. It does not assert that all four panels use identical minima.

## Replacing even the interface arrivals by extra contacts

**2b · Follow-up.** Extend U by complete rings of active contacts. The height of a home is the minimum number of such contacts back to U. A width $w$ observation includes every matched active slot in the induced network of homes of height at most $w$. The pairing of these extra slots must be supplied. An exit marker alone does not tell us where that contact goes.

Withhold all first versions and supplier slots. Keep the seven receiver identities, the home convention and U fixed. The [second replay](collar.cpp) computes the least pair (length, slot at the receiver) in lexicographic order. Each step costs one, as in the registered delivery rule. The comparison with that receiver's version and port table comes **after** its forecast. Only the contact test for service, the matching and slot order are needed to route. The signs check consistency.

**Depth lemma.** For a fixed receiver and target, take the least possible maximum height along any route realizing its full pair. The pair is recovered exactly at width $w$ if and only if this least height is at most $w$.

**Proof.** Restricting the allowed paths cannot improve their minimum. A minimizing path contained in the restriction attains the original minimum there. Conversely, attainment of that same pair in the restriction exhibits such a path. For versions alone the proof is the same with the slot omitted. Compute the heights in order of increasing path length. Each prefix of a shortest path is shortest. A better first slot on a nonempty prefix would improve the whole route. Among equally good prefixes, keep the one of least height, since extending by a given edge takes the maximum with the new height. This proves the recurrence by induction. [Formal statements on nested domains and slots](interface/README.md)

A [width 64 exploration](collar.json) recovered every pair. The minimum required widths for those pairs, computed inside that exploration, are below. Because the answers coincide with the unrestricted recorded pairs, and every smaller test is nested, these counts apply on the full archive.

| Receiver | 0 | 1 | 2 | 3 | 4 | 5 | Above 5 |
|---|---:|---:|---:|---:|---:|---:|---:|
| C or any one A | 152,772,681 | 568 | 144 | 30 | 16 | 1 | 0 |
| B, B⁻ or B⁺, each | 152,773,440 | 0 | 0 | 0 | 0 | 0 | 0 |

Fresh [width four](collar4.json) and [width five](collar5.json) replays built only the indicated rings. The first five sizes were 29,832, 29,810, 29,944, 29,802 and 29,772. At four there is one wrong version per near receiver, all at origin 1986912345. A [separate local check](audit/new/README.md) proves that every retained path to it arrives at least two counts late. It gives a common ten-step excursion reaching height five that realizes the correct answers for all four.

At five the **149,160 extra homes** suffice for all **1,069,414,080** pairs, including seven known home markers. The **1,069,414,073 nonhome pairs** have zero version errors and zero port errors. Hence five is the exact minimum for this family of complete rings and this delivery rule on this release. A smaller selection of individual contacts could suffice. The extra exterior records are distinct from the ten-round comparisons used to identify the internal network.

## Scope and replay

This establishes a finite reconstruction of the seven first-report tables, conditional on measured membership, named receivers, matched contacts and access to the pooled comparisons. Composition with the [inside-out map](README.md) gives one receipt count and three contrasts for each receiver. A count is a version on that receiver's journal. Neither its duration nor a unique physical ruler follows from routing. The test covers the registered first reports, with no prediction for arbitrary operators, later evolution or the area of a spatial boundary.

Use the [joined stream and contact files](README.md#reproduction), from the repository root, before changing into `Lean`. The two C++17 programs use POSIX memory mapping and little-endian arrays. The plan digest pins the first comparison. The rings are a follow-up.

~~~sh
out=model/candidate_laws/reciprocal_seam_v5/research/holography/receivers
python -B -m "$pkg.stock" "$scratch/rows" "$scratch/layout" --visits "$input/material/visits.u8"
python -B -m "$pkg.identity" "$scratch/rows" "$scratch/layout"
python -B -m "$pkg.identity" "$scratch/rows" "$scratch/layout" --early-slot
python -B -m "$pkg.surface" "$scratch/rows" "$scratch/layout"
python -B -m "$pkg.surface" "$scratch/rows" "$scratch/layout" --collar 64
for width in 4 5
do
    python -B -m "$pkg.surface" "$scratch/rows" "$scratch/layout" --collar "$width" --out "$out/collar$width.json"
done
~~~
