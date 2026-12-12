# Draft confirmatory task · Row 1 (gate G1)

**Unfiled draft. Local grade Partial. Filing verdict HOLD.** This draft is no upstream task, no registration and no authorization to send. Every result named below was known before the draft was written. A run under these gates is a reproduction of known results and supports no prospective claim (cautions 7.10 and 7.45 of the [submission guidelines](../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#745-do-not-count-a-registration-that-precedes-a-known-replay)). Machine-readable terms: [PREREG_DRAFT.json](PREREG_DRAFT.json).

## Inputs

- Candidate: Reciprocal Seam with its electric seam rule, as named in [PIN.md](PIN.md).
- Release `20261203-electric-seams-v1`; Level 202 run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`; camera SHA-256 `de1d0a637387f348154a8cbeba6578b70a9e062789adac0b318fba2596782020`.
- Births: rank 49 (owners 1557806150, 1557806151) and rank 5 (owners 1557806866, 1557806867). Their selection is not recorded ([PREMISES.md](PREMISES.md)); a filing for credit would state a frozen selection rule before the run.
- Preparation: three colour references outside both read regions, initial field with $G=0$ at every owner, vacant spectators, the booked route returned by `enclosure` in `enclosing_stations.py`.
- Readers: the disjoint rims and far contour of `enclosing_stations.py`; readings after 0, 1 and 3 face updates with $h=1/3$.
- No random seeds: all probabilities are exact branch weights.

## Gates

Units are e. A gate fails on any listed rejection.

| Gate | Pass | Rejection |
| --- | --- | --- |
| G1.1 Source identity | Every file matches [MANIFEST.sha256](MANIFEST.sha256) at the publication commit | Any mismatch: an integrity failure, no physical result |
| G1.2 Native joint law, each birth | Outcomes $(-1,0)$ and $(0,-1)$ with weight 1/2 each; cross moment 0; at 0, 1 and 3 face updates | Any positive-weight outcome with both readings nonzero; cross moment $\ne 0$ |
| G1.3 Owners' comparison | $G=0$ at every owner at every read stop | Any owner with $G\ne0$ |
| G1.4 Rim count | 9 disjoint rims at rank 49, 7 at rank 5 | Fewer rims |
| G1.5 Half-current control, same branch and readers | $(-1/2,-1/2)$ with probability one; cross moment 1/4; residuals $-1/2$ and $+1/2$ at the route ends | Whole readings, or any other cross moment |
| G1.6 Gain control, Level 1 sphere, three strict births | Gain 1/2: $(-1,0)$ and $(-1/2,-1/2)$, 1/2 each. Gains 0 and 2: some owner with $G\ne0$. Gain 1: no owner with $G\ne0$ | Any other receiver law, or a gain other than one with no residual |
| G1.7 Table control, same history | $Q=Y$ gives $(-1/2,-1/2)$ with probability one; $Q+(e/2)N$ gives $(-1/2,1/2)$ or its reverse | Any other cut law |
| G1.8 Completeness | Both strict-write outcomes, all four heralds, every read stop and every control kept | Any missing outcome or unrecorded exclusion |

A control that does not resolve its alternative leaves the run inconclusive.

## Commands

From the repository root, with the model dependencies installed:

```sh
row=model.candidate_laws.reciprocal_seam.openwave.row_01
python -B -O -W error -m "$row.enclosing_stations" --verify
python -B -O -W error -m "$row.spatial_degree" --verify
python3 -I -B openwave/1/headline.py
```

The gain and table controls replay from the mounted archive and the Collider with the commands of the [choice ledger](../../model/candidate_laws/reciprocal_seam/openwave/premises/choice_ledgers/README.md#reproduce) and the [topology closeout](../../model/candidate_laws/reciprocal_seam/openwave/row_01/topology_closeout/README.md#replay).

## The comparison that full credit needs

A reproduction under these gates leaves the row at its partial standing. The deciding comparison is the one the [solution sheet](../../model/candidate_laws/reciprocal_seam/openwave/solutions/row_01.md#the-experiment) names: an absolute current across unequal loads, read against a reference fixed independently of the charge table. It reads zero under the registered table and a half unit under the offset control $t=3/2$ in thirds. With it, a compact seam character coupled to the same records, or an equivalent native topological selector, is needed where fractional alternatives are representable. Neither is designed in gates here.
