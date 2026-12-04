# Causal order in the central Level 202 journal

A journal version records a completed comparison at one station, with the supplying station and preceding version for each new origin. These records determine an informational causal order. The earliest slice supplies original preparation readings and successively more remote reports of them. The version-zero origins in one receiver’s later past need not constitute a surface of equal physical proper time. Assigning this order a Lorentzian geometry requires observer measurements of clocks, ranges and which signals could reach which station.

The radius-7,904 release identifies observer offset 1,597,151,118 (the full address is in the receipt), seed 2026120202 and manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The radius-3,000 acquisition uses the same receiver and seed. The replay reads bounded native rows and verifies their enrolled seams against both endpoints' slot identities, service ranks and paired material readings. It reconstructs preceding snapshots and checks all 3,207 central first receipts through version 48 in both archives, including their initial loads and selected supplier slots. The two preparations produce identical reconstructed dependencies. The earlier, independent radius-3,000 replay agrees on event and ordered-pair counts at versions 4, 8 and 16. [Measurement receipt](causal.json) · [Independent short-prefix replay](../observer_tests/causality/ORDER.md)

## Three operational choices of event

The archive records a particular origin, a sharp vacancy at offset 1,360,085,543, reaching the centre at version 7,904. Its retained witness consists of 7,904 ordered handoffs. The peers’ native seam records verify each connection, and two independent dispatch orders reproduce the witness. All 31,240,560 pairs of events on this path are comparable. The path has the scope of one delivered record.

For the productive comparison order, each event is a commit at a named station and version. Draw an edge from its own preceding commit and from each peer’s preceding commit that contributed a canonically credited new origin. Transitive closure gives the order. The rank increases by one on each direct edge. Finiteness and that rank bound suffice for the informational causal-set theorem. The radius-7,904 replay produces 48,836 events and 165,000 edges in the centre’s past at version 48. Its closed interval from the centre’s preparation to version 48 includes 11,693 events. [Exported causal set](causal-order.json.gz) · [Finite causal-set theorem](../../../../Lean/ObserverPatchHolography/Provenance/CausalInterval.lean)

The full consultation order also includes every enrolled preceding-version comparison used to establish readiness, even if it supplied no fresh reading. Waiting and gateway crossing each take one version in that protocol. Thus two events at distinct versions are ordered exactly when the elapsed version count reaches the least enrolled hop distance. The pair-counting routine uses this distance identity and independently checks its result against literal transitive closure through version 16. The restriction to the diamond’s stations preserves all paths connecting events within the diamond. Any intermediate event on such a path is above the starting tip and below the ending tip.

| Event menu | Tip span in versions | Interior events | Strict comparable fraction |
| --- | ---: | ---: | ---: |
| Productive comparison | 16 | 453 | 0.281066 |
| Productive comparison | 24 | 1,507 | 0.246578 |
| Productive comparison | 32 | 3,541 | 0.240460 |
| Productive comparison | 48 | 11,691 | 0.238915 |
| All consultations | 48 | 12,364 | 0.231406 |
| All consultations | 64 | 29,669 | 0.225349 |
| All consultations | 96 | 101,365 | 0.222082 |
| All consultations | 128 | 243,529 | 0.220197 |

Intervals start and end at the central receiver. The fractions exclude both tips. Each counts strictly ordered pairs divided by the number of unordered pairs of distinct interior events. The productive count grows with exponent 2.95565 over the doubling from version 24 to 48. The consultation count grows with exponent 3.03707 over the doubling from 64 to 128. Three separated receivers at 12 hops from the initial tip give version-48 fractions 0.237829, 0.232332 and 0.236828 on the consultation order. The count exponent and fraction near 0.23 describe the protocol over these finite windows.

For a check as the receiver advances, keep the duration fixed in journal versions and shift the starting version. All 33 available placements of a 16-version productive interval through version 48 contain the same 453 interior events and 28,775 ordered pairs by count. The 25 placements at span 24 count either 1,507 or 1,506 events. The former has 279,809 ordered pairs and the latter has 279,787. The cumulative record count can grow while these fixed-span local order statistics hardly change.

## Comparing interpretations

Uniformly distributed events in a flat Minkowski interval have comparable fraction 8/35 in 2+1 dimensions and 1/10 in 3+1 dimensions. The measured menus and version windows are much closer to the 2+1 reference. The Lorentzian theorem additionally needs calibrated placement and time, agreement of physical causal cones away from their boundary, and an event count that converges to physical spacetime volume on a common diamond. These histories measure neither that volume nor a proper-time duration for the diamond. Two more tests explain why that distinction matters. [Proved reference values](../../../../Lean/Geometry/OrderingFractionFourDimensional.lean) · [Refinement and convergence premises](../../../../paper/tex_fragments/SOURCE_NET_CAUSAL_LIMIT.tex)

1. The 19-event productive interval through version 4 has a supplied flat 2+1 realization of all 171 order comparisons. A nonplanar flat 3+1 realization fits all the same comparisons, holding the central clock convention fixed. This exact ambiguity concerns the selected interval. It does not give an embedding of the entire version-48 past. [Coordinates and finite checks](../observer_tests/causality/ORDER.md)
2. Even the native equilateral two-dimensional chart cannot be used directly as a Euclidean travel ruler. Among 603 groups of two or more released sources with equal chart radius and equal initial sharp load, 458 groups contain different arrival versions. Two loads of one at offsets 1,597,152,651 and 1,597,158,412 have chart displacement vectors (−51, 0, 51) and (0, 51, −51) in barycentric units. Both squared lengths are 5,202 in the same units. Their actual versions are 36 and 48. A common emission version and one isotropic range-to-arrival relation with common delays predict equal arrivals on that chart. A different chart, source-dependent service delays or separate emission times can avoid this obstruction. [Equal-radius control](causal.json)

A physical dimension test would book the same two locally clocked tip events and independent tagged radar or field arrivals from witnesses spanning several directions. Calibrate flight times separately from known waiting at each endpoint. Vary or withhold each source signal to check which recorded dependency it causes. Then check event counts and causal relations on the same calibrated region across refinement. This would supply comparisons capable of distinguishing the 2+1 and 3+1 physical interpretations. The protocol order gives a finite set on which to choose those comparisons.

Reproduce from the RER root with Python, NumPy and SciPy. The command reads the mounted archives and writes the exported order and census to the chosen directory.

```sh
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
python3 -B -m model.candidate_laws.reciprocal_seam.cosmology.causal "$archive" --output /tmp/oph-causal
```
