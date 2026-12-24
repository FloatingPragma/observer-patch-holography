# Two triplets on the finer screen predict a coarser reading

[Hinge](README.md) · [Scorecard](SCORECARD.md) · [Preparation and reader](refinement.py) · [Tests](test_refinement.py)

**Receiver 3 on Level 1 reads (12, 12, 15) and then (9, 3, −45). It predicts that receiver 0 on Level 0 will read a first mean of −5.** It also predicts the three opening signs (−, −, −), the reversals (yes, no, yes) and the settled signs (+, −, +). Receiver 0 gets (−15, 12, −12).

These are separate Hinge runs with matched openings, starting from [seed 321](law.py) on Level 0. Each receiver counts completed incoming triplets from one and keeps all three exact integers in local side order. The mean here uses those integers. For the divided words of [run.py](run.py), the first mean is −5/3. The matching of preparations gives no conversion between elapsed times.

## 1 · When the repairs agree

[Refinement](screen.py) splits triangle h into three corner children and a central child 4h+3. Give both halves of each original side the original outward sign from the same parent. Set the new interior signs so every midpoint starts on target. This is an experimental preparation. The two repairs independently use the [ordinary rule](law.py).

The old corner votes are unchanged. At each midpoint the two exterior signs multiply to −1 independently of the input. Give every corner child a positive sign toward its centre. This makes all midpoint votes negative. To prepare the **+1 target**, pair the midpoints by paths of interior sides and reverse each side used an odd number of times. This is possible because the graph of midpoints is connected and has 30·4ᴸ vertices, an even number. The code pairs them on a spanning tree before either run. For the [flat control](SPHERES.md) the negative midpoint votes already suffice. Use the same rule at both levels.

**The two breadth-first trees must match.** Use the same old root corner with default increasing corner numbers at both levels. Sorted breadth-first search first reaches each destination by the lexicographically first shortest path. To see how this path refines, let d be coarse distance to an old destination. Give vertex v value 2d(v), and midpoint vw value d(v)+d(w). Neighbours differ by at most one. A subdivided shortest path attains that bound, so old distances double.

From v a shortest fine path must first head towards a midpoint whose other endpoint w is closer to the destination. The midpoint numbers around v preserve the order of those endpoints by construction. At the next step w is eligible and sorts before every midpoint. Repeating this argument gives precisely the subdivided coarse path. The order of destinations at a fixed depth is also preserved, since the first differing steps preserve their order.

A parent edge reverses exactly when the subtree below it contains an odd number of initial vote defects. All defects here are at old vertices. Thus both halves of each reversed old edge reverse, and no other side does. For depth d the fine layers 2d and 2d−1 reverse the corresponding first and second halves in the same respective order. Compare checkpoints after both layers finish. This argument iterates on matched refinements. Relabeling must carry the root, neighbour priorities and side orders with it.

## 2a · What one central child can infer

Index the three vertices cyclically. Side i starts at vertex i. Write $x_i$ for the parent reversal bit and $S_i$ for its settled outward sign. The child at vertex i sends to central slot i−1. Call its first two delivered words $a_i,b_i$.

1. The child has $d_i=x_{i-1}+x_i$ reversals. Its first word has magnitude $3(3+d_i)$. Hence the reader knows $d_i$ and $x_i=(\sum_j d_j)/2-d_{i-1}$.
2. Put $u_i=\operatorname{sign}(a_i)$. The centre has no reversals, so its first word to that child is $-9u_i$. Applying the packet rule once more shows that $z_i=u_i(b_i-9)/6$ is the sum of the child's two first exterior arrivals divided by three.
3. Each exterior term is minus the corresponding parent sign times a sending child's count. Counts lie between 3 and 5 since a tree cannot contain all three sides of a triangle. Equal signs give $|z_i|\ge6$ and common sign $-\operatorname{sign}(z_i)$. Opposite signs give $|z_i|\le2$. At least one pair is equal, so all three signs follow. Undoing the reversals gives the opening.

Across side i let $q_i$ denote the neighbouring parent's count. The two sending children there have combined count $q_i+3+x_i$, since both touch the shared side. Thus the parent's first exact mean is

$$
-\sum_i S_i q_i = \sum_i z_i + \sum_i S_i(3+x_i).
$$

**Limit of the reading.** On Level 0 change one opening sign at seed 321, either cell 0 side 1 or cell 1 side 0. In both matched refinements receiver 19 reads (−9, 12, 12) and (45, −33, −39). Receiver 4 on the parent screen reads (−9, −9, −15) or (−12, −9, −12). Its mean is −11 in both. Those six finer words cannot distinguish the parent lanes.

## 2b · What the receivers recover together

Pooling the central readings gives both orientations of every settled link and both reversal bits. The orientations must be opposite and the bits equal. The parent launch at each cell is three copies of $3+\sum_i x_i$. These readings therefore determine every subsequent coarse packet by the deterministic [free step](WAVE_READOUT.md), for as long as the free step continues with adequate precision. The comparison reconstructs a coarser run. It does not identify each coarse lane with a particular fine lane.

The tests run each side of the comparison on complete screens.

* **Matched +1.** All 27,900 local predictions agreed across 51 comparisons. These include levels 0→1 through 4→5 on seeds 321 and 881 with two choices of interior polarity, all 30 single-side changes on Level 0 at 321 and an additional common root at 881. The pooled prediction matched all 327,360 parent lane receipts over eight exchanges on the ten standard pairs.
* **Controls.** A settled blank gives zero reversals on both levels. Changing only the fine root, priority order or target can break the prediction. An uncompensated interior reversal in each standard pair gives 10 rejected and 20 wrong accepted readings among 13,640. Independently opening both levels from the same numerical seed gives just 23 matches, 12,213 rejections and 1,404 wrong accepted readings. The decoder cannot certify that the preparations match.
* **Six-cell ambiguity.** The matched flat control also passes. This test preserves exterior signs and the interpreted record. Equality of the two three-link transports between opposite cells of a hexagon would be an additional condition. Reversing the second path changes three signs, so its vote is minus the product of the two transports. Equal transports would select the negative vote.

For [A1, A2 and OPH-01](../../candidate_laws/REQUIREMENTS.md), this establishes a refinement of signs, repair checkpoints and the stated observer comparisons on the specified openings and trees. It leaves the complete carrier and overlap interpretation, the signed check, autonomous choice of preparations and timings, and unrestricted refinement open. Hinge remains a research candidate.

Run from the repository root with `python -m pytest -q model/archived_laws/hinge/test_refinement.py`.
