# Which journal entries can the measured positions predict?

**On the Level 202 survey a unit step picks out a possible neighbour. Actual delivery also requires both offers and a route.** When the positions of both holders could be reconstructed without their hidden contact, all 1,151,732 partner names came out correctly. The order of first receipts also supplies a sharp test of treating a report as a direct light signal.

[Spacetime paper, N.9](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=126) · [Distance from each end](ENDS.md) · [Replay](routes.py) · [Counts](routes.json) · [Independent counts](peers.json) · [Six histories](ring.json) · [Order proof](RingOrder.lean) · [Tests](test_ring.py)

## 2b · What can observer 0 reconstruct with the other holders?

Use `20261203-electric-seams-v1`, `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Observer 0 at 1597151118 has a local first home record and [13,113,716 origins](slice.json) through version 3000. The comparisons also need the other holders' port settings, offers and agreed neighbouring names on a connected set. We extract those local facts from the material tables. The central journal alone does not give this input. The archive supplies no direct light travel times.

Across teams the three signed count differences sum to ±1. The [range formula](ENDS.md) gives unit distance exactly when one count is ±1 and the rest vanish. Its direction selects the two ports. Within a team the nearest other position is farther away. Recover each partner, then check the offers separately. On the surveyed contacts the older [averaged ruler](ALIGNED.md) with cutoff one gives the same candidates. To see it, write Δm+Δn = s and Δm−Δn = t, integers of the same parity. The two coordinates are ((a+b)s−bΔh, bt), with a = √((1−c)/2), b = √((1+c)/2), c = 1/√5. For distance at most one, |t| ≤ 1. When Δh = 1 the only possibilities are (s,t) = (0,0),(1,1),(1,−1). Reversal gives the others and Δh = 0 gives only the same site. Routing alone therefore cannot test the missing component.

### Hidden partners

This is a retrospective test. We chose the mask after studying the full survey. At each first-team holder multiply its name by 2654435761 and take bits 28 through 31 counting from zero. For values 0, 1, 2 hide both ends of the corresponding U, V, W contact. No other value hides a link. The masking step knows the pairs. Placement only uses retained enrolments with local direction classes, taking a tree from observer 0. The locator receives the resulting integer positions, types and coverage. It sees no hidden name, vote or first receipt. Compare its proposed partners to the archive before scoring delivery. A second implementation uses a depth-first traversal and a different coordinate basis.

| Check | Hidden contacts | Complete reconstruction |
|---|---:|---:|
| Placed holders | 13,034,372 | 13,113,716 |
| Candidate pairs in the test | 1,226,890 | 19,618,548 |
| Both placed and correctly paired | 1,151,732 | 19,618,548 |
| Outside coverage | 75,158 | 0 |
| Two offers among pairs checked | 1,011,520 | 17,320,260 |
| Missing at least one offer | 140,212 | 2,298,288 |
| Exact first count | 11,705,826 | 13,113,716 |
| Exact count and supplier slot | 11,594,886 | 13,113,716 |

For the last two rows, use the previous-record union on the reconstructed mutual graph of **all placed** holders. The first count is the length of a shortest route. The least local slot at observer 0 among equally early suppliers breaks ties, with slot 3 for home. In the hidden test the incomplete chart gives 1,328,546 late counts and 110,940 right counts with a different slot. There are no early counts. In the complete case the spanning tree used the full enrolment list. It fixes 13,113,715 links, leaving 4,206,545 additional mutual links. This column measures consistency.

**Controls.** Granting every possible pair consent on the full chart brings 8,690,961 reports in early. The minimum crossing count |i|+|j|+|k| agrees with the archive for only 4,417,329 origins. Origin 1431023013 needs at least 2779 crossings and arrives at 2997. Even a faithful small window can miss a route. In the [16,608-holder extract](offers.npz) six first reports on the full local component appear two or four records late. The [six outside paths](routes.json) account for all of them. Flipping a mutual offer in the bounded replay removes the corresponding predicted link.

## 2b · Can direct light cones give the same order?

Take 1597151118, 1597151106, 1597150785, 1597150796, 1597150790, 1597151113 around one circuit. The [survey](ring.py) finds 3,645 six-cycles of this form inside the patch. At the chosen six receivers every shell out to 18 contains new reports. The [dependency rule](../../openwave/slice202/ranges.md#the-full-dependency-order-on-seven-histories) includes one's previous record and the neighbours' previous records. A difference in local indices of at least the shortest enrolled distance is necessary and sufficient for ancestry between distinct events. One step can cross at most one contact, and waiting supplies any excess. The thresholds are cyclic shifts of 0,1,2,3,2,1. This is a statement about written dependencies. Equal indices do not synchronize clocks.

**Five records rule out stationary sites in every Euclidean dimension** if flat direct light cones must reproduce both ancestry and incomparability exactly. Allow arbitrary increasing times on each holder and unit signal speed. With side sᵢ and opposite distance dᵢ, alternating between neighbours through indices 0,1,2,3,4 takes at least 4sᵢ. The opposite at 2 is incomparable to both endpoints, forcing that interval below 2dᵢ. Hence dᵢ > 2sᵢ for all six. But for pᵢ = xᵢ + xᵢ₊₃ and qᵢ = xᵢ − xᵢ₊₃,

    2 Σ₀⁵ sᵢ² − Σ₀² dᵢ² = Σ₀² ‖pᵢ₊₁ − pᵢ‖² + ‖q₀ − q₁ + q₂‖² ≥ 0.

Squaring and summing the required inequalities gives a negative left side. [Lean](RingOrder.lean) checks the algebra and the timing contradiction. The unit contacts still respect every actual dependency. Failure to receive a relayed report does not establish spacelike separation.

### A sharp control with changing scale

Hold the six measured directions about their fixed centre. Their normalized scalar products at separations one, two and three are q, −q and −1 with q = 1−2/(3+2/√5). Allow one positive radius rₙ for each local index, with arbitrary increasing times for the individual holders. For the mean assigned time Tₙ over six holders, averaging the neighbour and opposite inequalities separately requires

    Tₙ₊₁ − Tₙ ≥ √(rₙ² + rₙ₊₁² − 2q rₙ rₙ₊₁)
    Tₙ₊₂ − Tₙ < rₙ + rₙ₊₂.

Set xₙ = rₙ/rₙ₊₁ and f(x) = √(x²+1−2qx)−x. Two successive lower bounds imply f(xₙ)+f(1/xₙ₊₁) < 0. The function decreases strictly to −q. Starting with that lower bound on f(x₀), the [exact integer bounds](ring.py) use q ≤ .48644566, lower square roots and outward rounding. They give x₁ < 2.548936 through x₁₆ < .143846, where f(x₁₆) > .794 > q. No positive x₁₇ works. This excludes nineteen records per holder in this class.

The [eighteen-record example](ring.json) lists the radii and common time assignments in millionths. Direct integer comparisons bound all 5,778 event pairs, with .48644565 < q < .48644566. The [second check](test_ring.py) also compares the squared inequalities independently. The example is a compatible motion with extreme changes in radius. The observers have measured no such contraction.

For a control change the angle to that of a regular planar hexagon. For any finite M ≥ 1, use indices 0 through M, rₙ = 4(10M²+n²) and successive time gaps (rₙ+rₙ₊₁)/2 + 1. For consecutive radii a,b the square of this gap exceeds the squared side since 3(a−b)²/4 ≤ 48M² < a+b+1. For a two-step interval with endpoint radii a,b the gap is a+b−2. It falls short of the opposite and exceeds the second-neighbour chord since ab > 4(a+b). Three or more gaps exceed twice the largest radius. Thus the same order admits a different measured angle for arbitrarily long finite prefixes. The scale control leaves general motions and curved descriptions open.

## Replay

The first command reads the full mounted release and checks [the bounded extract](offers.npz). The others work with local receipts. All counts are exact on this prefix. The [separate end experiment](ENDS.md) gives the calibration and its uncertainty.

```sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
.venv/bin/python -B -m "$m.routes"
.venv/bin/python -B -m "$m.ring"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true --pyargs "$m.test_ring"
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam_v4/research/carrier_motion/RingOrder.lean)
```
