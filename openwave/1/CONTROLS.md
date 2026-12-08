# Controls and falsifiers (gate G3)

**Local grade Partial. Filing verdict HOLD.** All controls below are retrospective: they were run before this package was written. Every number is recomputed by [headline.py](headline.py) from [data/](data/) unless a research path is given.

## Claims, falsifying records and executed controls

| Claim | Record that would falsify it | Executed control and outcome |
| --- | --- | --- |
| Two disjoint rim observers never share the unit on the Level 202 releases | A positive-weight joint outcome with both readings nonzero; a cross moment other than 0 | Rank 49 and rank 5: $(-1,0)$ and $(0,-1)$, ½ each, cross moment 0, at 0, 1 and 3 face updates ([data/enclosing-stations.json](data/enclosing-stations.json)) |
| The same readers resolve a split | The half-current booking read as whole units | Half the exchange current on the same charged branch: both readers $-1/2$ after 0, 1 and 3 face updates, cross moment ¼, Gauss residuals $-1/2$ and $+1/2$ at the route ends (same receipt) |
| Gain one is the only gain that keeps every owner's comparison | A gain other than one with no Gauss residual | Level 1 sphere, three strict births, same readers: gain ½ gives $(-1/2,-1/2)$ on half the branches; gains 0 and 2 give whole units with cut different from enclosed charge on one branch and residuals $\pm1$; gain one gives no residual ([data/gain-sweep-rer.json](data/gain-sweep-rer.json)) |
| Rim sums are deformation invariant | Two rims around the same charge with different sums; a sum changed by a face step | Nested rims and three face steps leave every rim sum fixed on both releases; all 590 period basis entries stay whole ([data/spatial-degree.json](data/spatial-degree.json)) |
| The whole unit comes from the law beyond the alphabet | The same whole readings under a changed interaction with the same charge alphabet | Completed primary service moves $-e$, 0 or $+e$ on all 49 inputs; a quiet-swap law with the same alphabet moves thirds on 12 inputs ([data/primary-charge-transport.json](data/primary-charge-transport.json)); a changed four-site interaction gives regional excess $(0,-1,-1,-1)$ in thirds against native $(-3,0,0,0)$ ([data/fragmentation.json](data/fragmentation.json)) |

## (a) Changed-law controls on the row's own object

- **Half exchange current**, same Level 202 branch, same readers: changes the joint law from whole units to two sharp halves. This changes the claimed property.
- **Gain ½, 0 and 2** on the complete Level 1 sphere with the same readers. Gain ½ changes the claimed property. **Gains 0 and 2 return whole units as well.** On the integer headline alone these two controls give the same answer as the law; they are separated only by each owner's Gauss comparison and by the comparison of each cut with its enclosed material reading. The claim is therefore narrowed to: whole units on disjoint rims together with $G=0$ at every owner.
- **Charge table.** On the same strict history, pure hypercharge $Q=Y$ gives $(-1/2,-1/2)$ with probability one and the offset table $Q+(e/2)N$ gives $(-1/2,1/2)$ or its reverse, with the same Gauss balance and the same collar record ([data/topology-closeout.json](data/topology-closeout.json)). This control shows that the whole-unit outcome turns on the declared table, which is the reason for the local grade Partial.
- **Not run:** the half-current control and the gain sweep on the same Level 202 aperture with native spectator charges, and a changed seam coupling on the two Level 202 births themselves beyond the half-current booking.

## (b) Planted effects the instrument detects

- A separately supplied half-flux pair reads $-3/2$ in thirds on all four cuts of the catalogue rank-1 booking ([data/lepton-cut.json](data/lepton-cut.json)), with opposite nonzero residuals at the two stops.
- A visible colour stock on the Level 202 camera reads $+1/3$, and the period generator of the whole camera becomes $1/3$ ([data/spatial-degree.json](data/spatial-degree.json)). The rim instrument resolves thirds.
- At rank 49, four wrong seam reports and one erasure give an observation that fits both placements of the unit equally; the receipt records this ambiguity witness at the distance bound (`ambiguous_errors_each`, `ambiguous_erasures` in [data/enclosing-stations.json](data/enclosing-stations.json)).

These test the instrument and earn no credit.

## (c) Gates that are identities

- **Rim reading equals enclosed charge.** With $G\equiv0$ this is an identity of the graph (`balanced_cut_eq_charge`). It holds for every charge table and can fail only by an implementation error.
- **Whole receiver readings on the neutral route.** With the declared table, the weak lower stock and the double carry $-3$ thirds and every spectator is vacant, so every rim encloses a multiple of three. The integrality gate in `headline.py` can only pass on the declared table. It is an integrity check and no test of quantization.
- **$G$ preserved at gain one.** Each registered term preserves $G$ by construction (`gaussResidual_step`); the capture step of the replay checks $DE=\rho$ at every owner and every stop. Integrity check.
- **Face steps preserve rim sums.** Identity $DC=0$ (`preserves_budget`).
- **Distance certificate.** The number of corrected errors and erasures follows from the count of disjoint rims alone.
- **Gain one in the archived release.** The release producer writes each booked reading as the prior value plus the transferred charge; the ratio 1 on 22 of 28 archived booked-exchange endpoints records that the release ran gain one and is no measurement of the gain.

The joint law $(-1,0)$ or $(0,-1)$ itself follows from the strict write's two branches (weight ½ each), the table and the booked route. On the gain-one law with the declared table no run on this preparation can return two halves. The controls that can return halves change the gain, the current or the table.

## (d) Intervals, selection and power

No statistical statement carries a claim in this package. All probabilities are exact rationals from the complete enumeration of the strict-write branches. The two Level 202 births are two of the 37 authenticated strict births of the radius-24 aperture; no rule for selecting them is recorded ([PREMISES.md](PREMISES.md)). The changed four-site comparison ([data/fragmentation.json](data/fragmentation.json)) also lists 32,768 simulated shots per arm (seed 2026120301). These counts are draws from the exact probability ½. `headline.py` checks only that they sum to the shots per arm, and the exact probability carries the result. The sampled pointer studies of the research record, [regional moments](../../model/candidate_laws/reciprocal_seam/openwave/row_01/regional-moments.json) and the [one-cell seam field](../../model/candidate_laws/reciprocal_seam/openwave/row_01/seam_field/result.json), carry their own intervals and are not used here.

## Negative controls in the replay

`headline.py` rejects three changed copies of its inputs and prints the reason: two sharp halves in place of the rank-49 outcome $(-1,0)$; a gain-one receiver reading moved by half a unit; one disjoint rim removed at rank 5. These test the script and earn no credit.
