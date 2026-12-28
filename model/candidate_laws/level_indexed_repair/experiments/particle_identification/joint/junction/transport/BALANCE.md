# Can another station retain the whole signed reading and the extra work?

**No, for a single extra resident at any of the 36 calibrated origins on this Level 202 chart.** After a common trigger at S, the moving surplus can make any number of ordinary payments. At no stop away from S does it carry the whole signed difference with it. With arbitrary common funding the same exclusion holds **at clearance**. A joint reading during that more general experiment is possible. [Transient reading at U](../../rest_transfer/README.md)

This is a finite implication of the Level Indexed Repair v0.1 payment rule and the [measured ternary inventory](../../../charge/README.md). The law search remains open. Work here means an additional unit measured by payment prices. The ternary sign has no calibration as electric charge. An excitation could be extended, involve several differences or leave a trail. Neither a rest mass nor a proper time enters the test.

## 2a · What the observers compare

One preparation has a resident at S and the other has a vacancy there. Keep all other holdings and **every ready door** the same. In the first comparison each other site holds at most one unit. Give each preparation one grant at S and let the law run freely. The formerly vacant S can pay nothing. In the other preparation each next payment moves the one surplus to a working station with a resident, ends at a vacancy, or reaches a collector.

Call the current difference in holdings one unit at W. On disposable copies the three door prices recover local holdings and ready doors. Equivalently, start with the difference of one unit and sign \(q_S\) at S. Each paired ticket \(u\to v\) moves one unit and \(q_v\) of sign from u to v. This includes the change of ready door. All signed arithmetic is modulo three. Test whether W differs from S, W has the original sign, and **every other station has signed difference zero**. A local reading at W alone passes on [42 two-payment routes](README.md) with compensating signs elsewhere.

## 1 · Why long paths admit a finite test

Stop the single surplus at any working destination. No collector has received a payment along this walk. For each working contact the two directed counts differ by at most one.

To prove this, begin when the walk first reaches u, including its start if u is S. Divide the remaining walk at each third return to u. Before the third return in a piece, no directed edge can be used twice. The first repetition would require a fourth departure from its sender because the doors cycle. At u this requires three returns. Any other sender needs four arrivals in the piece, which already repeat an incoming edge. The returning edge itself obeys the same argument. Every complete piece therefore uses each outgoing and each incoming door at u exactly once. A final incomplete piece uses each at most once. Before the first visit there was at most one arrival into u and no departure from u. Thus u sends at most one more payment along a contact than it receives there. Apply the result from the other end for the reverse inequality. The argument includes a final catch at an initially vacant station.

A station one edge from a collector makes zero payments on that edge. Cycling limits its other outgoing counts to one and its incoming counts to two. At distance d along a working path to that collector, outgoing counts are at most \(2d-1\) and incoming counts at most \(2d\). Indeed, the previous station's incoming bound limits one outgoing count here. Cycling adds at most one on the other doors and the contact inequality adds at most one on the way back.

## 2b · Which comparisons rule out the transfer?

Only 36 stations have nonzero weight. A zero-weight station can gain sign only by paying a signed neighbour. Thus there are 85 possible sites for W including S. Extend this set by two working contacts to obtain 148 stations. Each has a verified path of at most 12 contacts to a physical collector, within the region until the last step. Hence counts up to 24 per direction suffice. At the outer edge leave both counts free within the bounds. The rim counts obey these inequalities regardless of the path length outside. No artificial absorber closes the region.

At u put \(r=1\) for S, \(-1\) for W and zero otherwise. Let \(d\) be its total payments and \(a_i,b_i\) its outgoing and incoming counts at the three doors to \(v_i\). A successful walk must satisfy

\[
 \sum_i b_i=d-r,\qquad
 q_S r+q_u(d-r)-\sum_i q_{v_i}a_i=0\pmod3.
\]

The first equation balances work. The second compares the opening and requested final signs. The [checker](all_lengths.py) tries every cyclic first door and every possible total through 72. It retains each compatible triple of incoming counts, with zero traffic to collectors. On a working contact, the pair \((a_i,b_i)\) must match the opposite pair in reverse. Removing a row without a match preserves every actual walk. If several choices survive, split on one station and repeat for **every** remaining row there. Even a consistent table with no realizable ordering would stop the exclusion.

| Initial sign | Pairs excluded while fixing S or inspecting W's available rows | Further pairs excluded after fixing W | Further pairs excluded by splitting | Surviving pairs |
| --- | ---: | ---: | ---: | ---: |
| 1 | 252 | 1,017 | 243 | 0 |
| 2 | 0 | 1,257 | 255 | 0 |

Run `python -IBS all_lengths.py` here for all \(36\times84\) distinct pairs. The reader recovers the weights from the existing calibration books and checks the physical contacts at Level 202. The [short walk enumeration](check.py) uses a separate method.

## What changes with several moving payments?

After any finite **common** ordinary funding, compare complete clearances. Move the grants to the opening for this calculation. Every payment made before a later grant remains legal with that grant already present. The [cyclic payment count argument](../../../../../RULE.md) fixes directed totals, final holdings and doors for every legal clearing order. It does not preserve journal order.

Clear the vacant preparation first. On the occupied preparation the same payments are legal, leaving just the extra unit at S on top of that clearance. If S is full, continue with the single surplus on those final doors. This determines all final work and signed differences. If the surplus reaches a collector, there is no extra working unit. Otherwise the proof above applies. The calculation predicts [all 30 paired terminal panels](../../rest_transfer/README.md) in the two-source archive.

Changing one initial door can [transfer both readings by one contact](handoff/README.md). The same count proof prevents that preparation from continuing to a second distinct destination at clearance.

This reordering cannot date a transient event. In particular U can report both differences on its second receipt in the two-source experiment. The conclusion also leaves open preparations with different initial doors, distinct grants in the two arms, or several extra residents.
