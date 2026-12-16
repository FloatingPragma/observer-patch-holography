# What a unit charge costs on the guide and which frequencies return

**2a · OW-20 and OW-31 are Open.** Each additional link costs the same electric increment at fixed background. A four-place release has four resolvable lines. No choice of three within one frequency zone reproduces the first two hydrogen spacings on either tested length.

[Data](range_lines.json) · [Experiment](range_lines.py) · [Independent rotations and positive control](test_range_lines.py) · [Registered operation](../../SPEC.md#the-local-comparison)

## One source and two experiments

Use the [2,049-holder guide](../slice202/guide.json), Level 202 r13952, seed 2026120202, shot 0, release `20261203-electric-seams-v1`. The [manifest](../slice202/receipts/level202-r13952/manifest.json) has SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The archive supplies contacts and priority order. Prepare three fixed positives at indices 1022…1024 and the mobile lower at 1025 (1375516533). Their charges measured in thirds sum to zero. Park the faces. Set the outward readings by signed prefix sums. Fixed exterior contributions cancel within one release. These are simulated follow-ups on a supplied line with separate continuing counts.

### OW-20 · Electric work versus a relay count

For each move of the lower one place farther right use another prepared copy. Ask the two holders for the one-visit hop probability p and on separate copies the odd probability o including the electric shift. The [price identity](../../research/contact_price/Prices.lean) gives the change g(1−2o)/p in the electric square term, with g=π/4. The other links are spectators. Add up the changes. The terminal lower is isolated at each new setting. This measures a static difference, with the work of preparation outside the comparison.

Calibrate a range on a separate empty path from holder 1024. At each link a neutral upper moves with certainty in two equal-price contacts. Use externally scheduled, successive releases along the outbound links and then back. Count the intervening waits on a matched schedule. At separation d the first holder gets the tag back in 4d continuing counts. This is an operational relay convention with the same link appointments at each distance. Two contacts per link are supplied.

| Added links | Return count | Work from d=1, zero background | Inverse-distance prediction with the first increment matched |
|---:|---:|---:|---:|
| 1 | 8 | 1/12 | 1/12 |
| 2 | 12 | 1/6 | 1/9 |
| 4 | 20 | 1/3 | 2/15 |
| 8 | 36 | 2/3 | 4/27 |
| 16 | 68 | 4/3 | 8/51 |

The measured jump is +3. For an incoming amount h in thirds, adding a link changes its reading from h to h+3 and its price by (9+6h)/108. Injections h=±1 bracket the baseline. Supply a compensating outward flux −h at the left end and +h at the right, so all internal prefix readings shift by h without altering the charges. A neutral upper changes no electric reading. At constant h the first and second increments agree. An attractive −K/d assigns the second one third the first, independently of the choice of K. Errors below one sixth of the first increment suffice to distinguish those ratios. More generally the same linear cost holds along any such tree path at fixed background. It cannot give a nonzero inverse-distance tail on an extended uniform relay.

**Limit.** The source is calibrated by its net charge. A three-dimensional far-field ruler, unconstrained field spreading and a prediction of the strength without a fit remain open. The comparison excludes only the proposed path interpretation.

### OW-31 · Return spectrum with an unmeasured late stop

Keep all links in the mobile segment enrolled. At length n=4 or 6 the priorities decrease from left to right. Activate the contacts in reverse spatial order. One period is n−1 continuing writes including waits. If the lower has moved j places the internal electric price is 9j/108 per write. An upper control replaces the lower by a neutral stock, uses zero exterior in the mobile segment and omits the held source. In both cases the launch holder asks whether the original stock is back.

On separate copies use a stable phase reference per period and the [supplied coherent idle comparison](../../SPEC.md#what-a-complete-cycle-can-still-predict) to read both signs of the return amplitude mₖ at k=1,…,n periods. Each plus probability is (1+Re mₖ)/2 or (1+Im mₖ)/2. Fix m₀=1 and use conjugation for negative lags. Form the two tables

    Gᵢⱼ = mⱼ₋ᵢ,     Bᵢⱼ = mⱼ₋ᵢ₊₁,      0 ≤ i,j < n.

G is the Gram matrix of the first n snapshots. A positive minimum eigenvalue means they span the registered single-stock sector. U=G⁻¹B represents the period on that basis. Predict a direct occupation probability |(G Uᵏ)₀₀|² on a fresh copy at k=2n+1, without an idle arm. The checks multiply independent local rotations in vacancy order.

| Mobile places | Stock | Smallest eigenvalue of G | Held period | Predicted and direct return | Minimum spacing error in radians per period |
|---:|---|---:|---:|---:|---:|
| 4 | Lower | .019273 | 9 | .413536 | .068311 |
| 6 | Lower | .001728 | 13 | .398487 | .021857 |
| 4 | Neutral upper | .016766 | 9 | .125000 | .135748 |

Test a [hydrogen-like sequence](https://openstax.org/books/physics/pages/22-1-the-structure-of-the-atom) C−D/k², k=1,2,3. The second spacing must be 5/27 of the first. Allow **every** ordered triple of resolved phases in one frequency zone, either sign and any cut of the phase circle. The table minimizes |second−(5/27)first|. An injected four-line control containing the first three hydrogen levels succeeds even with a shifted phase and reversed sign. The late probabilities agree within 10⁻¹⁰. These are calculated rates.

**Resolution.** Suppose each plus probability has error at most 10⁻⁷ including reference calibration. The table errors have norms at most η=n√8·10⁻⁷. Conjugating the pencil by G⁻¹ᐟ² gives a unitary against the identity. At any point along a linear perturbation the distance of a reported eigenvalue z to its spectrum is at most (1+|z|)η/λ, where λ is the tabulated minimum eigenvalue before rounding. Hence it is at most 2η/(λ−η) < .0021. The disks are disjoint (centres more than .5 apart), so continuity preserves one line per disk. The angle error is at most arcsin(.0021) each. Even twice that error times 1+5/27 leaves the spacing discrepancy. These are precision requirements for a laboratory repetition.

**Limit.** Boundaries confine the input. Neither discrete return lines nor a late revival identifies a self-bound atom. The check leaves phase unwrapping across multiple zones, physical frequency, other geometry and autonomous binding open.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.atomic_guide.range_lines` from RER.
