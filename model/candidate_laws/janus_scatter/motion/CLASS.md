# Can a different local turn move a single sign?

**Only with more information, within the class below.** On the [regular contact chart](REGULAR.md) every group of five or fewer negatives on a positive background returns in place for all nine homogeneous cyclic sign rules that pass a simple biased test. Six suffice for some of the rules. To carry an isolated negative, one extra binary distinction suffices. Reversibility and motion then force how it changes.

This is a constraint on the sign operation in Janus Scatter and on possible alternatives. It is a calculation on an unlimited chart. The final law remains open.

## 1 · What is assumed and what can be checked?

Use the same deterministic map at every home. It takes the three incoming signs to three outgoing signs and consults nothing else. Relabelling all slots by one cyclic step must relabel the outputs in the same way. Demand two properties.

* Every outgoing triple is possible for some incoming triple.
* Give each incoming slot an independent negative with probability $1/3$. The mean number of outgoing negatives must be less than $1+2/9$.

The second condition permits a finite resolution test with an upper bound on the mean. It can also be evaluated exactly by weighting the eight input cases. No observer has to estimate the density of an unspecified background. This biased comparison is a chosen requirement. The limits below also apply directly to any cyclic map that preserves sign count on every triple.

The first property makes the map a permutation. There are two rotation-invariant inputs and two orbits of size three. The map can interchange the two constant triples, interchange the two nonconstant orbits, or do both. The first interchange adds $3(8-1)/27=7/9$ to the outgoing mean compared with the incoming mean of one. The second adds $3(4-2)/27=2/9$. The strict bound excludes both. Fair inputs alone would leave every permutation tied.

It follows that each count is preserved. On a triple with one negative the only choice is a cyclic shift $s$ of that position. On a triple with two negatives choose a shift $d$ of the sole positive position. Thus the whole class is described by
$$
(s,d)\in\{-1,0,1\}^2 .
$$
The [check](test_class.py) also tries every permutation of the eight words. This argument uses no premise about a particle.

## What the nine rules can carry

Reflecting the chart exchanges slot 1 with 2 and the two coordinate axes. It negates both shifts. If $s=d$ every sign follows the same fixed permutation of slots, around a six-contact face or back and forth along one edge. The remaining cases reduce to three.

| Representative | Result on the regular chart |
| --- | --- |
| $(1,-1)$ | [Scatter](REGULAR.md) needs six negatives and six suffice. |
| $(1,0)$ | A single negative turns forward. Two return on the same contacts. Six are necessary and sufficient. |
| $(0,1)$ | A single negative returns on its contact. Two turn forward. Even six cannot translate. |

Use the [first meeting enumeration](REGULAR.md#why-a-smaller-group-cannot-move), starting with all three possible single slots even when the isolated sign only echoes. For $(1,0)$ the numbers of stored shapes at sizes one to five are 3, 18, 318, 6,159 and 144,288. Every checked group returns in place, the longest joined return taking 5,550 exchanges. The six triples
$$
(0,0,2),\ (1,-1,0),\ (1,-1,2),\ (2,-1,0),\ (3,-1,1),\ (4,-1,1)
$$
translate by $(-1,0)$ in 246 exchanges. For $(0,1)$ the counts through six are 3, 6, 26, 141, 885 and 5,552 with longest joined return 206. The checks use integers. They leave larger groups open.

## How much information does an isolated sign need?

Keep the empty background fixed. In the isolated sector require one outgoing negative for each incoming one, and allow it a tag which can take two values. Use only its slot $k$ and tag $b$, no outside orientation, alternating schedule, entry counter or earlier journal. For cyclic relabelling and invertibility the isolated map has to be
$$
(k,b)\longmapsto (k+t_b,\pi(b))
$$
for some shifts $t_b$ modulo three and a permutation $\pi$ of the tags. Slot translations act transitively for each tag. The images of the two tag classes have to be disjoint.

With one tag or a tag that never changes, each trajectory returns after two or six exchanges. So the two tags must swap. If $t_0+t_1$ is nonzero modulo three, over three double steps the first outgoing slot takes all three values once and the second does too. The displacements are differences of their contact offsets. Their sum vanishes. The zero shifts together also give no movement.

The sole remaining choice up to tag naming is
$$
(k,b)\longmapsto(k+b,-b),\qquad b\in\{+1,-1\}.
$$
Starting on A, the two steps now give $e_k-e_{k+b}$ at every repetition. That is a nonzero translation. On two or three occupied inputs one can, for example, return all tags on their own contacts to complete a reversible count-preserving local permutation. The motion test imposes no such collision rule.

This minimum concerns the number of distinguishable local inputs available when an isolated signal passes. It requires two versions of an occupied slot and one empty version. It says nothing about the cost of their encoding in an entire journal. An existing pair of pulse signs could supply the distinction if the repair retains the required relation from one contact to the next. Independent fresh masks alone do not retain it. Any change must also be tested against the observer comparison probabilities and the entropy conditions that restricted them.

## Check

~~~sh
python -m pytest -q model/candidate_laws/janus_scatter/motion/test_regular.py model/candidate_laws/janus_scatter/motion/test_class.py
~~~

The [sphere records](README.md) test the majority and fixed turns. They give no evidence for the additional tagged service or for an elapsed time per comparison.
