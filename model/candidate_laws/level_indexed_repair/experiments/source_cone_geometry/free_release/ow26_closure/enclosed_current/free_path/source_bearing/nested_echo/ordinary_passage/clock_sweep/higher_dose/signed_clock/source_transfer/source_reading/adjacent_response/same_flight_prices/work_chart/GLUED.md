# Nine observers can agree on every range and infer opposite directions

The 97-source books give 36 pair distances among nine observers on each of three work rulers. All 36 can coexist exactly in one closed, three-dimensional piecewise Euclidean space. Two versions give opposite signs for the velocity change toward source 5 at both turns of the recorded passage 7→18→35→52. Both preserve the directions to the previous and next stations. The volume also varies while every price and every centre bearing stays fixed. These are explicit alternative spatial interpretations of the same records.

**How to realize the prices.** Give each observer a regular octahedral room of inradius ε = 1/16. Its eight faces correspond to the eight other priced observers. For pair i,j, join small equilateral regions at the two face centres by a straight triangular prism of length $L_{ij}=d_{ij}-2ε$, where d is the square root of the purchased price. The central axis and both face normals form a centre-to-centre path of length d. The smallest measured triangle slack $d_{ik}+d_{kj}-d_{ij}$ exceeds 0.560, 0.602 and 0.622 respectively at bids 6, 12 and 24. These exceed 2ε, so the positive lengths L themselves satisfy every strict triangle inequality.

A journey through several prisms spends at least ε leaving its first centre, at least the full axial length of each connecting prism, and at least ε approaching the final centre. Every indirect route is longer. An excursion returning to the same mouth can be replaced by its straight mouth chord. Equality on the direct route requires both face centres and the prism axis; the shortest path fixes the indicated face normal at each end. Now glue two copies along their entire remaining boundary and retain the nine named centres in one copy. Folding the double onto the original is 1-Lipschitz and fixes those centres. Their unique direct routes run inside that copy, so doubling preserves ranges and bearings. The geometry has seams and may have concentrated curvature.

**The opposite sign.** At each of 18 and 35 take the outward unit normals toward predecessor, successor and source proportional to (1,1,1), (1,−1,−1) and (1,1,−1). Their components are divided by √3. Exchange just the faces for 5 and 25 at both turns to reverse the source direction. If the two legs follow their shortest paths at positive speeds p and q, the change from incoming to outgoing velocity projects onto the shortest-path bearing to 5 as +(p+q)/3 in the first account and −(p+q)/3 in the second. During the source-97 purchase, 18's first recorded credit came from 7 and 35's from 18. Those native entrances are the same in both constructions. Neither 5 nor 25 is a native neighbour of either turning observer. The price connections define virtual distances; native signals still follow the measured numbered ports.

**Volumes of the closed double** in cubic work units, with outward-rounded bounds. A mouth's side is the stated fraction f of its octahedral face side. The volume equals $72√3 ε³ + 3√3 ε² f²\sum_{i<j}L_{ij}$, obtained from the nine rooms and 36 prisms in each copy.

| Work bid | Half-width mouth | Quarter-width mouth |
|---:|---:|---:|
| 6 | 0.204626–0.204627 | 0.073991–0.073992 |
| 12 | 0.200229–0.200230 | 0.072891–0.072892 |
| 24 | 0.196702–0.196703 | 0.072010–0.072011 |

Run `python3 -IBS glued.py` to reproduce the distance checks, signed source entrances, tangent projections and volume intervals from the [seven-station books](../books.json.gz) and [two additional station books](../turnbacks/books.json.gz). Distinguishing these accounts needs an independent measurement that relates the local source bearing or regional volume to the putative ruler. A causal embedding, a smooth spacetime and a gravitational equation would require additional measured premises.

### How many spatial dimensions do the ranges require?

Take just stations 16, 18, 25 and 52, chosen after collection. In an interval or line, a middle station lies on a shortest path between two others. On a circle, arrange the four stations in order. Some two consecutive gaps have combined length at most half the circumference, since the four such sums average half the circumference. This again places a middle station on a shortest path. At least one of the triangle equalities must therefore hold in any connected one-dimensional length manifold, including one with boundary.

All corresponding triangle inequalities in the received ranges are strict. If every range changes by at most δ, an individual triangle slack changes by at most 3δ. On bids 6, 12 and 24, fitting *any* one-dimensional length manifold requires changing at least one measured range in this quartet by more than 0.3018, 0.3116 and 0.3098 work units, respectively. A branching graph falls outside this one-dimensional manifold test.

Two spatial dimensions already suffice. Use one regular octagon of inradius ε per station, put a small interval at the centre of each side and glue a rectangle of length $d_{ij}-2ε$ between the corresponding intervals. Doubling across the boundary gives a closed surface. The same shortest-path and folding proofs preserve all 36 ranges. Conditional on the work ranges being exact intrinsic distances, the minimum possible spatial manifold dimension here is **two**. Selecting three as the physical dimension requires another observer reading. Neither construction assumes the effective space has the topology of the screen.

### A displacement that would select one of the two bearings

The two constructions agree on the distance between every pair of priced homes. Repeating a bid between two of those homes with the same ruler cannot distinguish them. The opposite-angle witnesses are at **18 and 35**. In either chamber take two small displacements $+s$ and $-s$ from its centre along the known direction to its predecessor. Use $s=ε/16=1/256$ work units in this example. Keep source 5 fixed. If d is its range from the centre and c is the cosine between the displacement and the source normals, the squared ranges obey $d_-^2-d_+^2=4dsc$. The respective charts have c = +1/3 and −1/3.

Unfold the source tube and its two terminal rooms across their mouths. The straight chord from either displaced point to 5 stays within s of the central line, inside even the smaller mouth's inradius ε/(4√2). The shortest alternate centre route through other tubes costs at least the measured triangle slack minus 2ε extra. Moving the endpoint by s can change either route length by at most s. The verified gap exceeds 2s, so the chord remains shortest. The two charts give opposite signs at a finite displacement. [Exact bounds for each ruler](glued.py)

Implementing the comparison requires an observer record identifying these two displacements and their shared direction, plus a source echo with a calibrated turn delay if echoes are used for ranging. The present nine price bids measure station centres. Both displaced readings remain to be made.
