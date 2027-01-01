# How many unobserved vertices do six terminal cut patterns require?

**1 January 2027 · [OpenPhysics-Bench 10](https://openrsi.foundation/openrsi-physics/tasks/rep-p3-holographic-6party-v2/).** Seven observers specify which of them should stand on each side of a division. The other vertices are free to choose either side. We ask how many such free vertices any network must have to give the requested minimum crossing costs. The answer permits arbitrarily many edges with arbitrary positive real weights and a common positive rescaling of the target.

| Ray | Minimum internal vertices | Edges of witness | Exceptional triples | Possible signatures after pruning | Covers checked | Final contradictions |
|---|---:|---:|---:|---:|---:|---:|
| 110 | 6 | 18 | 4 | 16 | 235 | 4 |
| 145 | 7 | 21 | 5 | 25 | 593 | 18 |
| 146 | 5 | 18 | 5 | 23 | 0 | 0 |
| 168 | 8 | 25 | 6 | 37 | 1,374 | 20 |
| 180 | 5 | 19 | 6 | 30 | 0 | 0 |
| 181 | 6 | 21 | 6 | 34 | 109 | 8 |

The same six graphs attain the [edge minima proved by Denis Titov](https://openrsi.foundation/openrsi-physics/commons/r/PCR-368/). The new optimization is over **vertices**, including every denser competitor. Minimizing edges alone leaves that question undecided. We claim no higher edge score, official checker run or historical priority.

## Input and replay

Run `python3 -IBS check.py` here with Python 3.10 or later. This checks the six graph witnesses by enumerating all internal assignments. It checks the entire lower bound using integer arithmetic, including 50 short contradictions. No optimization software or network is needed.

The [certificate](proof.json) gives each target in binary mask order 1 through 63 with A the low bit, followed by B through F. O is outside. Complementation gives the other cuts on seven terminals. Each witness uses letter names for terminals and integer names for internal vertices. The vectors are computed from the [six checker-accepted graphs](https://github.com/DTitovAI/physics-commons-research/blob/7643bb7537a9c419b158eee41b9289f913517e9b/problem-10/submission/graphs.json). The upper examples are the first smallest-vertex entries in the [published minimizer table](https://github.com/DTitovAI/physics-commons-research/blob/7643bb7537a9c419b158eee41b9289f913517e9b/problem-10/minimizers.json), with names shortened. The lower bound does not use that classification or its edge minima.

## From every graph to a finite list

Use one vertex per terminal in a finite undirected graph. Divide capacities by the common scale, remove loops and combine parallel edges. Write $h$ for the target. The first reduction uses [Titov's minimum-side and uncrossing construction, sections 2 and 3](https://github.com/DTitovAI/physics-commons-research/blob/7643bb7537a9c419b158eee41b9289f913517e9b/problem-10/proof.md). For clarity the needed implications follow here.

For terminal set I let C(I) be its inclusion-minimal minimum side. The intersection and union of two minimum sides with the same terminals are minimum by cut submodularity. Thus C(I) is unique and contained in every minimum side for I. The same argument for nested terminal sets gives nested minimal sides. For disjoint terminal sets the cut costs of two sides sum to at least the costs of their two differences, by edge counting. Taking minimal sides forces them to be disjoint.

Contract each singleton minimal side into its terminal. Every chosen minimum survives by nesting and disjointness. The terminal degrees in weight equal the singleton costs. Every pair costs the sum of its singleton values, ruling out terminal-terminal edges. For each triple with that same additivity the terminal-only side is optimal. Call the other triples exceptional. All cuts are determined by sets of size at most three.

Mark each internal vertex by its memberships in the minimal sides of exceptional triples, in lexicographic order of the triples on ABCDEFO. A signature cannot select disjoint triples. Merge equal signatures. All selected minima survive, and every cut in the quotient lifts to an original cut, so costs stay fixed. The minimal sides of exceptional triples are still contained in every corresponding minimum. If we started from a vertex minimizer, the reductions cannot remove even one internal vertex. Thus we may restrict attention to subsets of the possible signatures, each used at most once.

## Removing impossible vertices and links

Index terminals 0 through 6. Place all allowed signatures in increasing mask order starting at 7, temporarily including unused isolated vertices. The prescribed singleton, pair and ordinary triple sides contain their terminals alone. The exceptional triple sides contain precisely their terminals and the signatures selecting that triple. Include the empty side and all complements. Each of these sides is tight, meaning it costs exactly the target for its terminals.

Each pair of masks X,Y in `steps` denotes already tight sides. The verifier checks that their terminal costs sum to the terminal costs of their intersection and union. The difference of the corresponding graph costs is twice the weight between the two set differences. Since every cut costs at least its target, these links are absent and both new sides are tight. These steps were extracted from the published uncrossing procedure and are verified separately.

Here is a further use of minimality. If any derived tight side contains an exceptional terminal triple but omits a signature selecting that triple, the signature **cannot be occupied**. Otherwise the minimal side of that triple would fail nesting in a tight side for a superset. This test is applied only to real vertices. An omitted isolated placeholder is harmless.

## Covering the required contacts

Assume a vertex minimizer with fewer internal vertices than the witness. Every terminal has a neighbor by its positive singleton cost. For every exceptional triple T, each of its terminals must touch a selected signature inside C(T). If one terminal had no such neighbor, removing it would lower the cost by its singleton value, violating pair additivity. These requirements give a list of sets of allowed signatures, each of which must be met.

The verifier enumerates all sets meeting these requirements up to the proposed smaller size. At an unmet requirement it branches on the first chosen member and excludes earlier members. Once all requirements are met, it tries every possible additional subset within the bound. This covers all sizes, including the possibility that the smallest cover alone is insufficient.

Two additional tests use the possible links within each chosen set.

* Every internal vertex needs at least three distinct neighbors. A leaf is removable. A degree-two vertex can be replaced by a direct edge of the smaller incident weight, since this gives the exact minimum over that vertex for either placement of its neighbors.
* Each connected internal component inside C(T) must touch **all three** terminals of T. Removing that component strictly raises the cost by minimality. If it touched only a proper subset, adding the component to that subset of terminals alone would realize the same strict saving over their singleton sum, which is impossible. The check uses the graph of possible links. Its components are unions of actual components, so the same necessary test applies.

For each surviving choice the certificate supplies a list of cut masks and integer multipliers in `exclusions`. Number the chosen signatures locally after the terminals in their listed order. Every side gives a lower inequality on the weighted sum of crossing edges. Negative multipliers are used only on known exact sides. The verifier checks that the combined target is strictly positive and that **every possible edge** has nonpositive combined coefficient. This contradicts nonnegative weights. Linear programming helped find the combinations, but only their integer verification enters the proof.

## The OPH comparison

The target values above are supplied by the benchmark. The graph used for the [seventeen-facet experiment](../cuts/README.md) is a separate test of how far the same observer records reach. Its reference law is [level-indexed repair v0.1](../../SPEC.md). The final law is unknown. At Level 0 the single additional grant at observer 0 gives 129 matched payments. Observer 0 records payment 34 on door 0 at credit 98, and observer 3 records it at credit 95. These are local readings. No conversion of payment counts into physical entropy or area is assumed.

**2b · No choice of seven terminals in that release realizes any of the six rays.** The [second replay](panel.py) checks all positive rescalings without assuming an order of the terminal names. Run `python3 -IB panel.py` with NumPy and the adjacent [cut verifier](../cuts/verify.py).

1. All measured costs are integers. The singleton costs on ray 110 are 1,1 and five 2s. Each other ray has three 2s and four 3s. Thus any common scale is an integer, by subtracting the two singleton levels.
2. If only two selected observers must be on opposite sides, the least cost equals the minimum target among all separations of that pair. The script checks that this is the smaller singleton value on each target. Compute the 595 pair minima by integer flow, checking the residual cut at the end. Choose the high-cost terminals first and the low-cost ones second, sorted within each group. All pairs of high-cost terminals must realize the high cost, and all other pairs the low cost.
3. The residual divisions also have to cost at least the target minimum over all subsets with the same numbers of high and low terminals on one side. For the five rays sharing singleton levels take the smallest such lower bound across the five. The survivors get a full check of the multiset of all 63 cuts up to complementation. Its failure rules out every permutation within either group. The verifier for eight terminals supplies these values by allowing both side choices of an extra observer and taking the smaller cost.

| Target | Scale | Pair matches | After residual cuts | Matching multiset |
|---|---:|---:|---:|---:|
| 110 | 2 | 2,688 | 293 | 0 |
| 110 | 4 | 7,056 | 1,975 | 0 |
| Other five | 2 | 22,050 | 1,349 | 0 |

No other scale passed the pair test. This excludes the specified release and counting rule alone. Different openings, a changed observer registration or a different count would require a separate proof.
