# A single-release clock bound that applies to the complete Level 202 sphere

The [three-receipt comparison](free_turns/README.md) attains the full-turn bound at 32674335. A second observer predicts nine full turns from one weighed capture on a prepared instrument. Every isolated flight admits a common period of three local receipt intervals. Equal duration for individual receipts can fail.

For many units together, the [opening-to-settlement bounds](CAPACITY.md)
give **3,205 to 3,456 receipts at observer 0** on the full
Level 202 opening with stock four and placement one. The
ordinary bounded simulation gives a disjoint interval.

On the complete sphere, **one released surplus can advance any one resident's receipt clock at most 282 times** on the preparation below. The same conservative bound holds at every full level from six upwards. This is a finite implication for every site and every initial choice of paying doors. Testing a particular particle resonance still requires identifying the observable that oscillates.

**Preparation.** Each working register holds one parked unit. Admit one additional unit somewhere and give no further funding. Use the whole-sphere convention in the [repair rule](../../../RULE.md#1--substrate-and-local-transition): both lanes collect at every unprotected physical home numbered 139 modulo 257. At most seven homes are protected by two readers and five sources. Door service visits all three contacts in cyclic order. A receipt exclusively attributable to this isolated release advances the receiving station's clock by one.

**Every site is close enough to an absorber.** Each triangle lies in a block of 4,096 consecutive physical IDs descending from its ancestor six subdivisions earlier. The contact graph within that subtriangle is determined by those six subdivisions. Discard any paths that leave the block. Depending on the block's starting ID, a particular residue class modulo 257 gives 15 or 16 candidate collecting homes within it. At least one of the eight nearest candidates remains a collector, regardless of which seven homes are protected. For paths that encounter another collector first, that earlier contact already suffices. Crossing flips the lane; both lanes at a collecting home absorb.

| Maximum number of exemptions in a block | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Upper bound on distance to an unprotected collector (contacts) | 31 | 60 | 62 | 65 | 78 | 90 | 93 | 94 |

The calculation checks all **1,052,672** pairs of local home and residue using the actual subdivision numbering. The same within-block graph is verified independently on all 20 coarse faces. The farthest eighth-candidate distance occurs, for example, at local home 1024 with candidate residue 55. The first eight distances there are 8, 35, 58, 58, 64, 71, 87 and 94. The checker also reconstructs this witness using breadth-first search. Paths around the edge, the actual protected sites and neighboring blocks may yield shorter distances. [Enrollment](PLAN.md) · [Exact distances and witness](readings.json) · [Calculation](check.py)

An independent planar calculation reproduced all eight maxima. It labels each subtriangle by the three integer strips containing its interior. The number of separating grid lines is exactly the path distance within the convex parent. If the whole-sphere preparation also requires the default readers at physical homes 0 and 3 and places the five sources in five different coarse faces, neither reader is a candidate and at most one source can protect a candidate in a block. In that narrower case the second-candidate distance of 60 gives at most **180 local receipt ticks**. This extra assumption is unnecessary for the 282-tick result. [Independent interval calculation](intervals.py) · [Source placement](../../../opening.py#L61)

**From distance to a clock bound.** Before absorption the one spendable unit follows exactly the cyclic walk. Root the comparison at any receiving station. Each completed excursion is three returns to that station. Completing d excursions visits every vertex out to d contacts, so absorption at distance at most 94 permits at most 281 returns from the root. Add at most one incoming tick for the initial arrival if the release began elsewhere. The self-contained excursion argument below gives the stopped-walk construction. The mathematical input is [Florescu, Levine and Peres, *The range of a rotor walk*, Lemma 2.4 and Corollary 2.5](https://arxiv.org/abs/1408.5533).

**Physical scope.** This result uses the registered regular absorbers on physical addresses and leaves the whole graph implicit. It does not extend the patch-specific counts or use its artificial boundary. It bounds the temporal support of the passive, single-release receipt channel even as level grows. The number of ticks changes with the selected observer; none is an elapsed time in seconds. Stable collective responses, earlier stored records read by a new probe, temporal correlations in a continuously excited system, and an isolated particle passing out of a detector's acceptance all require their own comparisons. The existence and mass of any particle species remain open.

Run `python3 -I -B check.py` with NumPy and SciPy to reproduce the table, and `python3 -I -B intervals.py` for the independent strip-distance calculation.

## Why three returns expose the next layer

Replace each edge leading into a collector by a separate undirected leaf. Allow the leaf to return the unit only in this mathematical extension. The working vertex keeps its three cyclic exits. Before the first visit to any leaf, the extended walk and the real isolated release have identical steps.

Root the walk at the receiver. End an excursion on its third return to the root. Until that point no directed edge can be used twice. Indeed, the first repeated directed edge would require a vertex to issue more often than its degree. At a vertex other than the root this requires more arrivals than its degree, hence an earlier repetition of an incoming edge. At the root the excursion has already ended before a fourth issue. This also applies at degree-one leaves. On a completed excursion every site that makes a full turn therefore receives along each of its incoming edges.

After a completed excursion, the last exit from each visited nonroot vertex points toward the root along a tree. Following consecutive last-exit edges strictly increases the last departure time until the path reaches the root. During the next complete excursion the root receives along all its incoming edges, including those from this tree. A child that sends along its previous last exit must first complete an entire turn, because its next door was the successor of that exit. The child then receives along all incoming edges too. Proceeding down the tree shows that every previously visited site takes a full turn, visiting all its neighbours. The first complete excursion already visits all neighbours of the root. By induction, after d complete excursions every vertex within d contacts has been visited.

If a collector is reachable within d contacts, the paid walk must therefore stop before completing d excursions at that receiver. It can return at most 3d−1 times after a launch there. A launch elsewhere can have one additional receipt on first arrival. The bound is attached to one named local receipt clock. It supplies no upper bound on a particle's lifetime outside that detector.
