# Can first responses recover the contact distances?

**Janus Scatter · Agreement and Echo controls · 2a and 2b.** A home counts how many of its active publications preceded its first negative turn. With Agreement, those counts reconstruct the chart on both tested screens. They predict all 34,000 held-out counts and absences. With Echo the same method misses 22,814. This test uses one prepared moving sign. The final law remains open.

[Plan](RANGE_PLAN.md) · [Reader](ranging.py) · [Full-book digests](ranging.json) · [Independent checks](test_ranging.py) · [Surface reconstruction](surface.py)

The [direct receipt reader](RECEIPT.md) recovers the missing antipodes from the same books and handles multiple launches. Even with this correction, a [fixed-turn explanation](BLIND.md) predicts exactly the same first counts.

## What is actually read?

Use each incoming slot with either tag as in the [alternating preparation](../README.md). Leave all other opening contacts empty. The home receiving the first occupied report is the source. It counts zero if its first active publication already has a negative turn. Each other home counts on its own list, without seeing the source's turn, the tag or the opening copies. If coverage stops new publication before a change, report absence. An empty preparation gave no changes. The two services use matched openings and identical sign trajectories.

| Homes | Active entries | Detected pairs on first release per source | Missing pairs | Errors on five other launches per source, Agreement | Errors, Echo |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 5 | 380 | 20 | 0 / 2,000 | 1,085 / 2,000 |
| 80 | 11 | 6,320 | 80 | 0 / 32,000 | 21,729 / 32,000 |

The detected and missing counts are for Agreement, including self-pairs. The two sets of observers compare counts after collection. Put a link where the first release gave one, find minimum path lengths, then predict the other five releases. Predict absence beyond the publication budget. Under Agreement each home has three reciprocal links. Each missing pair is antipodal on this chart. Under Echo the inferred contacts fail the reciprocal degree-three test. Its error counts use the directed links actually inferred, treating an unreachable home as absent.

As a second measurement each home kept just the incoming and fresh first directions in contact order. On 64 additional releases of the negative launch at address 0 per level, the [angular reader](README.md) recovered all 980 turn signs including those after the first change. It agreed on all 100 counts or absences. The extractor used envelopes to sort pages, then removed them. This is a repeated preparation on one launch per level. Under independent ideal releases the same likelihood bound gives at most $980(5/8)^{32}\exp(5\cdot10^{-11})<0.00029$ for any tie or wrong sign. It does not certify resolution from one release.

## 1 · How the target constrains the rule

Keep the tagged transfers, fresh comparisons and stop. Require an invertible update of the older own turn $a$ given the latest own turn $b$, the three latest neighbour turns and the parity $u$ of incoming occupation. Assume permutation symmetry of the contacts' turns, no preferred common orientation, and persistence for either uniform background without a source. The update must have the form
$$
\delta=a(-1)^{f(k,u)},\qquad k=\#\{\text{neighbour turns different from } b\}.
$$
Indeed, a bijection of a bit must preserve or reverse it. Reversing the orientation convention on all turns leaves the reversal decision unchanged. There are only eight cases for $f$. All unavailable initial turns are positive. Source parity is an input choice.

Before the first change at a home, $a=b=+1$. A home at distance $d$ links cannot be reached by the source or a turn change before entry $d+1$. At that entry the neighbours one link nearer have already changed if the target held at smaller distances. Other neighbours still report their initial orientation on the words just received. So $k$ equals the number of neighbours one link nearer. The source may itself arrive along a shortest path.

The [enumeration](test_ranging.py) over starts, tags and readers gives these cases within the publication budget. Each entry counts author and preparation pairs.

| Homes | $(0,1)$ | $(1,0)$ | $(1,1)$ | $(2,0)$ | $(2,1)$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 120 | 1,440 | 360 | 240 | 120 |
| 80 | 480 | 21,120 | 3,360 | 11,760 | 1,200 |

All five must reverse for first response at the shortest allowed delay. The empty uniform case $(0,0)$ must preserve. Conversely these decisions give the claimed response by induction. There is no case with three nearer neighbours before the stop. Echo uses $f=(k+u)\bmod 2$ and loses responses when the two changes cancel.

## The cost of the other two decisions

The two untested values $f(3,0)$ and $f(3,1)$ still matter after first arrival. Score how often one missing incoming bit can be recovered when all others are known. With one neighbour turn omitted there are eight assignments of the other two relative turns and the input parity. With parity omitted there are eight assignments of the relative turns. The score counts contexts in which flipping the missing input changes the answer. These are counts of truth table entries with equal weight.

| Two remaining values | Recover neighbour out of 8 | Recover parity out of 8 | Smaller count |
| --- | ---: | ---: | ---: |
| 0, 0 | 3 | 1 | 1 |
| 0, 1 | 2 | 2 | 2 |
| 1, 0 | 2 | 2 | 2 |
| 1, 1 | 1 | 1 | 1 |

Maximize the smaller count and require that adding odd input parity never suppresses a reversal at fixed neighbour turns. Only $(0,1)$ remains. These are explicit design priorities. They yield a rule that need not read $b$ at all.

**Reverse the older turn if the neighbours disagree or the incoming count is odd. Otherwise keep it.**

Both services recover the older turn exactly. With Agreement, if the neighbours disagree, changing one incoming sign has no effect on the turn at fixed other readings. Across the matched runs including the empty ones this costs 11,880 of 36,300 possible single-sign recoveries on 20 homes and 293,760 of 1,269,840 on 80. Echo loses none. This is a test of the turn as a recovery check with a given missing input. The original signed word can still carry that bit.

## What the counts imply about a surface

As a follow-up, enumerate every simple circuit through six links in the recovered undirected chart. Suppose each circuit of length five or six bounds one disc. On 20 homes there are twelve pentagons. On 80 homes there are twelve pentagons and thirty hexagons. Every edge occurs twice and every pair of incident edges once at a vertex. Thus each vertex link is a triangle, and these discs give a connected closed surface with Euler characteristic $20-30+12=2$ or $80-120+42=2$. In either case it is a topological sphere. The check uses no coordinates or cyclic order. The face convention is supplied. No unique physical surface follows.

The counts also exclude one immediate interpretation. Take one author and its three neighbours. Their measured link distances from the centre are one and their mutual distances are two. In a Euclidean embedding of any dimension, three unit displacement vectors $x_i$ would have
$$
\sum_{i<j}\|x_i-x_j\|^2=9-\|\sum_i x_i\|^2\le9.
$$
The three squared distances would have to sum to twelve. Even a free common scale cannot turn the counts into straight distances. A propagation model could instead assign paths along the chart. The counts supply no proper durations, independent bearings, volume, curvature or stress calibration.

## Replay

Follow the [setup](README.md#replay) and run

~~~sh
python -B -m model.candidate_laws.janus_scatter.alternating.echo.ranging "$KERNEL"
~~~

The stored histograms use $-1$ for absence. The graph digest covers sorted neighbours as bytes in home order. The replay verifies each complete Collider settlement with independent Python repair and retains the empty control in the direct digests.
