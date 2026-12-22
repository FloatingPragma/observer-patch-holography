# 2a · How much of the preparation does observer 0 need?

For one mode observer 0 needs three sums per [meter round](FIELD.md). On level 3 this takes 1,344 numbers at the receiver after summation, from 2,007,936 distinct readings. The experiment replays the four saved primary preparations through a tree of enrolled contacts. It uses the load record to initialize the mean. It reads no terminal outcome.

## What the homes send

The lowest positive eigenvalue k of BᵀB has three independent modes on these spheres. The homes agree on one by projecting the unit coordinate of corner 0 onto this whole eigenspace and normalizing the result to v. This fixes the sign and removes the choice of axes within the triplet. The contacts and weights are available as calibration. Every seam contributes once through its lower-address home with the reading in the agreed orientation. Each corner contributes through its lowest-address home.

The first and third sums weight the two difference reports by Bv/√k. The middle sum weights the momentum reports by v. Each home adds its own contributions to the partial sums from its children. It sends the result to its parent on a breadth-first tree rooted at 0, breaking ties by the order of discovery in the gateway lists. No contact outside the sphere participates. In exact arithmetic induction from the leaves gives the three projections at 0. The mode recursion in [conditioning.py](conditioning.py) then depends on these projections alone.

[The replay](reduced.py) also rounds every transmitted partial sum to the nearest signed b-bit integer in units of 64/2ᵇ, saturating at the endpoints. Local arithmetic remains floating point. Observer 0 uses this approximate transcript in a separate two-coordinate implementation of the continuous filter. The forecast is the mean position due to preparation after 2ᴸ free rounds. An identical external kick would cancel from the difference. The control drops the message precision to four bits. These errors compare forecast means with the full record on the same preparation. They do not estimate the uncertainty of a single detector outcome.

| Level | Reports | Sums at 0 | Tree depth | Full forecast | 12-bit change | 4-bit change |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 288 | 12 | 5 | −1.84660 | +0.00360 | +1.33446 |
| 1 | 5,640 | 60 | 11 | −1.02451 | −0.00185 | +0.72965 |
| 2 | 107,712 | 288 | 23 | 1.24678 | +0.01530 | −0.90306 |
| 3 | 2,007,936 | 1,344 | 47 | −1.72335 | +0.01479 | +1.22344 |

No message reached overflow. Without rounding the largest absolute error was below 2 × 10⁻¹⁵ in this replay. The level 3 tree transmits 1,344 scalars on each of 1,279 links. Its depth counts dependencies when a whole packet can pass in one exchange. Bandwidth and storage for weights and raw meters remain assumptions. This is a retrospective calculation, with no proof that an answer arrives before release. The result concerns one direction and four records. It gives no uniform cutoff bound for [finite meters](FINITE.md).

From the repository root run `python -m model.candidate_laws.chime.reduced`. The input files are `records/L/home.json` and `records/L/monitor.npz` with L from 0 through 3. The receipt hashes the concatenated edge and rate arrays in C order and reports the predictions, counts and relay errors.

## A3 · A restricted minimum of relative entropy

[Maximum randomness](../../../docs/BASIS.md#the-three-premises) is relative to a compatible reference and a set of constraints. Fix the load history and measurement schedule. Use the finite family of real preparation reports, counting any copied or sign-reversed report once. On each patch take as reference τ the product of independent centred Gaussian pointer errors of the declared variances 1/(2fs). Restrictions agree. The joint preparation law G is Gaussian by the linear circuit. Independent pointer noise of positive variance makes its covariance nonsingular.

Suppose the constraints fix the first and second moments of these reports on each patch to the circuit values. For any competing distribution P with those moments, log(dG/dτ) is quadratic and therefore has the same expectation under P and G. Subtracting gives

```
D(P ‖ τ) − D(G ‖ τ) = D(P ‖ G) ≥ 0.
```

Singular competitors have infinite relative entropy. Positive weights and a finite cover that determines the family give equality only for the Gaussian family. A cover containing the whole delivered record suffices. This argument establishes the minimum conditional on the moments. Independent calibration of the constraints remains a separate requirement.

For the ideal canonical modes one can say more under the full conditional moment constraints. Each nonconstant mode has covariance determinant 1/4. Centre and squeeze it to covariance I/2. Its mean excitation number is then zero, so positivity forces its ground projector. Pure marginals force the product across the transformed modes. Thus the feasible conditional family on these modes is unique for those moments and minimizes relative entropy to any compatible faithful reference giving finite divergence. The common mode, the other registers and the discretized message law lie outside that statement. Neither minimum establishes A3 for the whole candidate.
