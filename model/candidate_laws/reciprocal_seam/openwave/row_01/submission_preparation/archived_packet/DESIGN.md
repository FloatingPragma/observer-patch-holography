# Design · Row 1 · Charge quantization (gate G0)

**Local grade Partial. Filing verdict HOLD.** This design records known results. Every result below was computed before this package was written, so the document is retrospective and no preregistration. [Choice ledger](PREMISES.md) · [Method note](METHOD_NOTE.md) · [Controls](CONTROLS.md)

## The published test

Official requirement ([OW-01](../../model/evaluation/openwave_criteria.json), upstream source [MODELS.md line 101 at `d4fc3e40`](https://github.com/openwave-labs/openwave/blob/d4fc3e4046c472f4ad38468df8dddfa1f97bac97/MODELS.md#L101)): "Exhibit an integer topological electric charge and exclude division of one unit between two half-charged excitations." Simplest static test, as the [acceptance review](../../model/candidate_laws/reciprocal_seam/openwave/acceptance_review/assessment.json) records it: "integer topological charge; a split e → e/2 + e/2 impossible". The official M10 mark of row 1 at OpenWave `a592cc61` is 🚧, on the Interval Echo pin.

| Clause | Observers and records | Observable | Interpretation | Control |
| --- | --- | --- | --- | --- |
| Integer electric charge | Owners on a closed rim of enrolled seams; each holds its reciprocal signed readings in thirds of e | Rim sum divided by three | Charge enclosed by the rim, given every owner's balanced comparison $G=DE-\rho=0$ | Same rim on a blank preparation reads zero; a visible colour stock gives a third on the same camera |
| Topological | Rim observers at nested and deformed rims | Equality of rim sums across rims that differ by neutral owners, and across face steps | Deformation invariance of the enclosed reading | Face circulation changes individual seams and leaves every rim sum fixed |
| Exclude one unit divided between two half-charged excitations | Two observer sets on disjoint rims, around the birth and around the distant stop, read the same release copy at the same stop | Joint law of the two rim readings; first, second and cross moments | Whole unit at one place gives cross moment 0; two sharp halves give 1/4 | The same readers with half the exchange current deposited on the same charged branch read $(-1/2,-1/2)$, cross moment 1/4 |

## Candidate and domain

Candidate: Reciprocal Seam, [specification](../../model/candidate_laws/reciprocal_seam/SPEC.md), with its [electric seam rule](../../model/candidate_laws/reciprocal_seam/SPEC.md#electric-seams). This is not the official M10 pin; see [PIN.md](PIN.md).

Domain: release `20261203-electric-seams-v1`, run `level202-r7904` (manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`), radius-24 aperture centred on owner 1557806886 (camera SHA-256 `de1d0a637387f348154a8cbeba6578b70a9e062789adac0b318fba2596782020`). Two archived strict births: rank 49 at owners 1557806150 and 1557806151, rank 5 at owners 1557806866 and 1557806867. Rank is an order label of the archive, no elapsed time. The changed-gain comparison uses the three strict births of the complete Level 1 sphere of the same release, seed 2026120113.

## Named observers

| Release | Near receiver: reporting stations around the birth | Far receiver: reporting stations around the stop | Booked route |
| --- | --- | --- | --- |
| Rank 49 | 14 owners, 1557806145 to 1557806862, listed in [the receipt](data/enclosing-stations.json) | 10 owners, 1557806868 to 1557807054 | 11 owners, 1557806150 to 1557806871 |
| Rank 5 | 9 owners, 1557806497 to 1557806879 | 4 owners: 1557806485, 1557806518, 1557806519, 1557806524 | 9 owners, 1557806866 to 1557806518 |

No owner reports to both receivers. Each receiver uses only its own rim crossings. The clock of each receiver is its own record of the stop: it reads after 0, 1 and 3 declared face updates. These counts order its readings and carry no duration. The two receivers compare readings of one release copy at one stop; that comparison names the stop and needs no common time.

## Supplied inputs

- **Declared construction.** The electric seam rule with gain one, the charge table $(0,1,1,1,0,-3,-3)$ in thirds, the face chart and the face step $h=1/3$.
- **Supplied preparation.** Three positive colour stocks (owners 1557803650, 1557803281, 1557803290 at rank 49; 1557803288, 1557803290, 1557804580 at rank 5) outside both read regions, which balance the double; an initial field with $G=0$ at every owner; vacant spectators; the booked route of full exchanges from the birth owner to the stop.
- **Native record.** The camera's addresses and enrollment and the archived strict outcome at each birth.
- **Commissioned apparatus.** The rim sums, the far receiver's contour, the half-current booking and the separately supplied half-flux reference.

## Prediction quoted from the theory

[Flagship, `sec:whole-charge`](../../flagship/from_observer_consensus_to_standard_physics.tex#L1914), lines 1914 to 1917: "On two prescribed routes of the radius-7,904 slice, disjoint rims of enclosing observers read $(-1,0)$ or $(0,-1)$, each with probability $\tfrac12$ and with cross moment zero. Depositing half the native current at each hop makes both read $-\tfrac12$ with cross moment $\tfrac14$". Lines 1926 to 1928 of the same section name the open link: "Gauss fixes the seam gain, and the declared charge table fixes the zero of charge per unit of load. The remaining link is the experiment that reads a response of the code to a phase of the seam link".

## Falsifying outcomes

| Claim | Outcome that would count against it |
| --- | --- |
| Whole unit on disjoint rims | Any positive-weight joint outcome with both receivers nonzero, or a cross moment other than zero |
| Rims read the enclosed charge | A rim sum that differs from the enclosed table charge while every owner reads $G=0$ |
| Deformation invariance | Two rims enclosing the same charge with different sums, or a sum changed by a face step |
| The readers resolve halves | The half-current booking read as whole units, or a cross moment other than 1/4 on it |
| Gain one is the only balanced gain | A gain other than one that keeps every owner's $G$ |

## What the law contributes

The law moves the unit as one whole stock along the booked route and keeps $G$ balanced at every owner. Given the declared table, the rim reading equals the enclosed table charge at gain one by an identity of the graph (`balanced_cut_eq_charge`). The whole unit therefore follows from the table, the gain and the balanced preparation. Under pure hypercharge $Q=Y$ the same history gives $(-1/2,-1/2)$ on the birth cuts. The zero of charge per unit of load ($t=0$) is supplied by the table. This is the reason for the local grade Partial ([solution sheet, link 6](../../model/candidate_laws/reciprocal_seam/openwave/solutions/row_01.md#the-chain)).

## What was known before the runs

All results were known. The electric seam rule entered the law in commit `161baf823` on 3 December 2026, during the row's work; the row record states that "The row's one-cell design supplied that coupling" ([row record](../../model/candidate_laws/reciprocal_seam/openwave/row_01/README.md#measuring-the-spatial-degree)). The enclosing-station script and receipt entered in commits `8a322579b` and `cc06c1313`, both 3 December 2026. The gain sweep, its Lean module and its ledger entered in commit `99a09691a` on 6 December 2026, on the registered law ([choice ledger](../../model/candidate_laws/reciprocal_seam/openwave/premises/choice_ledgers/README.md)). The independent audit of 6 December 2026 moved the local grade from Demonstrated to Partial ([audit](../../model/candidate_laws/reciprocal_seam/openwave/AUDIT_20261206.md)). A later run of the same design is a reproduction.
