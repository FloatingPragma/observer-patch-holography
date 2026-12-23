# Two failed votes survive the loss of any one home

[Hinge](../README.md) · [Plan](SYNDROME_PLAN.md) · [Receiver](syndrome.py) · [Receipts](syndrome.json) · [Tests](test_syndrome.py)

**On any refined icosahedral sphere, with any fixed spanning tree of the corners, the homes can identify any two initial vote failures from the low two bits of one fourth arrival per home, even if one home is missing.** The opening is promised to have either zero or two failures. This restriction matters even on 80 homes. The result uses Hinge settlement and free packets. It protects a classical preparation label. The final law remains open.

## 1 · What is corrected?

A side separates two triangular homes and joins two corners. Relative to a settled sign table, changing one side toggles its two endpoint votes. The list of failed votes is a binary syndrome, the record of which parity checks failed. The [tree repair](../REVERSALS.md) toggles the unique set of tree sides with those odd endpoints. For two failures this is exactly their connecting path. For no failures it is empty.

A **corrupted sign** is different from a **missing report**. If one side of an otherwise settled opening is corrupted, the tree restores the entire table only when that side belongs to the tree. Otherwise it leaves the changed side and the rest of a cycle, all votes satisfied. The tree is optimal in this limited sense. A fixed binary linear map from vote syndromes to flips can restore at most $V-1$ different single sides on a sphere with $V$ corners. Its domain of even syndromes has dimension $V-1$ and the single-side corrections are independent coordinate vectors. A nonlinear decoder can return every single side since its endpoints identify it. The distinction concerns the sign table, with all signs compared in their original frames.

## 2a · What each surviving home sends

Fix a common tree, known incidence and a start of local packet groups. At home $h$ take the fourth incoming integer on lane zero. The [fourth-arrival theorem](../REVERSALS.md#1--what-the-repair-preserves) gives the number of incident repaired sides as $(y_h-3)\bmod4$. It is 0, 1 or 2. Any lane and any positive multiple of four would suffice. The report needs two bits. No one supplies the tree path, the prior signs or the actual repairs to this reader. The missing address is known. A missing copy after delivery does not model a lost packet during execution.

## 2b · Why one erased address never hides the pair

For a path $P$ let $w(P)$ be its vector of incident side counts, indexed by triangular homes. Include the empty path. We prove that two different paths in the same tree differ at **at least two homes**.

1. Colour the sides of $P\setminus Q$ red and those of $Q\setminus P$ blue. Every home contains at most two coloured sides since they belong to the same tree. A home containing both colours must contain a corner common to the paths, where those sides meet.
2. There are at most three such mixed homes. Intersections of paths in a tree are connected when nonempty. If the intersection is a segment of positive length, only its two ends can have both colours. Each has at most one side of each colour and these can share at most one triangle. If the paths meet in just one corner, at most four coloured sides meet there. Its cyclic list has length five or six, so at most three pairs of consecutive coloured sides occur. Disjoint paths have no mixed home.
3. Suppose all counts agree except possibly at one home. Every agreeing home has zero or two coloured sides. The total number of incidences is even, so the exceptional home also has zero or two. In the graph joining homes across coloured sides every nonisolated home now has degree two. There must be a cycle, since the paths differ.
4. Such a cycle crosses at least five sides. Draw a simple dual cycle through the triangles. It separates the sphere into two regions and the crossed sides form the cut between their corner sets. A single corner has at least five incident sides. A pair has at least eight sides leaving it. If each region has at least three corners, the planar bound $3n-6$ on internal sides in each region and the total $3V-6$ leave at least six crossing sides.
5. The cycle would require at least four mixed homes, contradicting step 2. Thus deletion of any one entry leaves every vector distinct.

The minimum distance is **exactly two**. Compare no failures with the two ends of a tree side. Only its two incident homes change. Losing both conceals that change. One unknown wrong home is also too much in general, since changing just one of these two entries gives a report one substitution from either possibility.

The [six-cycle failure](../REVERSALS.md#2b--when-the-cells-can-identify-every-reversed-link) still holds. Around a sixfold root the two alternating triples of spokes give the same incident counts and can give identical entire free waves. Each triple has four odd endpoints. Neither is one simple path. Restricting the preparation is essential.

## Exhaustive small screens

For each pilot take settled signs from the first reports. Test the blank and every unordered pair by flipping a shortest path in the full corner graph, breaking ties by increasing corner number. This controller does not restrict its path to the repair tree. Run the literal repair and four successive packet exchanges. Check against the array execution. The receiver builds a separate dictionary from paths in the **tree alone**, masks one address before comparison and rejects ties. For adjacent endpoints also test the stronger recovery of the pre-fault table.

| Level, root, pilot | Blank and pairs | Correct with each possible missing home | Single faults restored by repair | Original tables recovered by observers |
|---|---:|---:|---:|---:|
| 0, 0, 14130262 | 67 | 1,340 / 1,340 | 11 / 30 | 30 / 30 |
| 1, 12, 14130263 | 862 | 68,960 / 68,960 | 41 / 120 | 120 / 120 |

The last column uses the additional promise of one side fault, and first reports with home 0 removed. First delivery signs identify the settled signs because launch counts are positive. The other endpoints supply the three lost signs. Undo the inferred repair path and the one corrupted side. Compare every sign with the pilot only afterwards. A general opening path cannot be recovered from its endpoints alone. The tests also compare all distances directly on three further trees with reversed priority. The detector uses a collective comparison. Its exhaustive dictionary is for small screens. No local protocol for assembling the reports is assumed to have run.

## Why the standard closed surface code needs more

As a **comparison only**, put one qubit on each side and impose a product of $Z$ at each corner and a product of $X$ on the sides of each home. This is the closed [surface code](https://arxiv.org/abs/quant-ph/0110143) with the two bases named in the order of the vote test. Its two types of checks overlap on zero or two sides. With $E$ sides and $F$ homes the corner and home checks have ranks $V-1$ and $F-1$. Indeed the binary incidence matrix of a connected graph has only the all-rows dependency, and both graphs are connected. The ranks add because the two Pauli types are independent. Euler's identity gives $V+F-2=E$. The simultaneous fixed sector has dimension one.

Even keeping only a proper subgroup generated by products of those checks cannot give distance growing without bound on the same side qubits. Some original check lies outside the subgroup modulo signs. It commutes with the retained checks and acts nontrivially on their common code space, since adding it supplies an independent binary constraint. Its weight is at most six. Thus a nonempty stabilizer code encoding at least one qubit in this restricted class has distance at most six. Changing the carriers, generators or protection criterion can change that conclusion.

Hinge itself computes the vote repair and sends integer packets. This comparison adds no quantum check to the executable law. Neither a coherent logical degree of freedom nor a moving particle follows from recovery of the two locations.

## Replay

~~~sh
python -B -m model.candidate_laws.hinge.packet_clock.syndrome
python -B -m pytest -q model/candidate_laws/hinge/packet_clock/test_syndrome.py model/candidate_laws/hinge/test_reversal_readout.py
~~~

Each SHA-256 covers the concatenated compact JSON arrays of four deliveries, with each delivery flattened in home and lane order. The pilot comes first, then the blank, then pairs in lexicographic order. The [independent checks](test_syndrome.py) include the binary ranks on Levels 0 through 2.
