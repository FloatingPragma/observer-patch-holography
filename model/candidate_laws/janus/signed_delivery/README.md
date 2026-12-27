# What changes when a verdict routes the next record?

**Janus v1 followed by an experimental memory rule.** On 80 homes, two observers share 25 exclusive pairs of eight marked comparisons. Pooling all journals yields all 28. A surface with one handle supports at most 24 if its full causal reachability explains those entries. A surface with more handles remains possible. The final law remains open.

[Publication plan](PLAN.md) · [Both copies](CONTACTS.md) · [Local operation](delivery.py) · [Reader](reader.py) · [Receipts](results.json) · [What light would have to do](../../../evaluation/universes/FIVE_IMAGES.md)

## 1 · Substrate

An entry witnesses a pair if exactly those two among the selected events can reach it along the dependency arrows. Count the whole past, including older deliveries. One entry must contain both origins. Combining two different readers' lists does not make an entry.

With one ordered journal per home and all dependencies local, the pair graph is a [minor of the contact graph](../../../evaluation/universes/FIVE_IMAGES.md). On a sphere it has at most $3n-6$ edges for $n\ge3$ unrelated releases. In particular five give at most nine pairs. The [v1 controls](../test_five_sources.py) attain nine on both sizes. On 80 homes, seed 2012, Ada's own seal at (0,4) precedes five collections at (6,7), (9,7), (4,8), (3,8) and (13,8). Nine pairs occur at events common to the final pasts of 0, 4, 8 and 11. The pair of 3 and 13 occurs nowhere. These are reconstructed dependencies. The seal is a common predecessor.

A misleading detector gets ten. In the 20-home settlement at seed 1044 mark seals 0 through 4. Count only new arrivals at collection radii two and three at homes 5 through 9. All ten pairs appear. Keeping prior reports gives just five pairs across **all** collections. This discrepancy concerns the reader on the same settlement.

### A second journal

Keep all of v1. After each home has its complete collection, use the two reciprocal verdicts it holds at contact $ij$. Across that contact,

$$
b\longmapsto b\mathbin{\mathrm{xor}}[w_{ij}\ne w_{ji}],\qquad b\in\{0,1\}.
$$

Thus a disagreement exchanges the two addresses. The matching is reciprocal. The parallel control keeps $b$ fixed everywhere. Two is the least uniform bound on the number of ordered journals per home permitting ten pairs in this local class. This statement concerns independent chains, with no transfer between them inside a home during delivery. An implementation which lets the second journal read the first would change the order.

Each journal starts from the home's last retained v1 direction. Ask one fresh Janus question on contact slot $b$ using the [planned draw](PLAN.md). The neighbour confirms the signs with the ordinary stateless comparison. An address $2h+b$ identifies the author. All journals release. Each **comparison** enters the author's and the questioner's reserved slots. The subsequent **publication** seals the local answer and the incoming answers. These are distinct choices of source event. No fresh answer uses another one as input.

An entry at position $r>0$ records the previous local entry, the previous entries from its three assigned neighbours and the seals first learned there. Copy each page by the native signed relay, check every repeated copy and keep the dependencies as immutable references. The reliable addressed envelopes and references are supplied. Votes determine routing. The released signs are payload.

A journal can advance when its neighbours have the required earlier entries or have finished. It stops at the first check with no new origin seal. By induction the cumulative publications at position $r$ form the closed radius-$r$ contact ball in its connected component. A shortest path to any missing origin crosses the next shell. Absence of growth implies coverage, even in the disconnected control. Neighbours' final radii differ by at most one. Every growing update has all three predecessors. A finished neighbour can be missing only on a final check. Among unfinished journals one with the shortest book can always advance. A finite bound on the number of entries and stop checks gives termination. Induction fixes each entry under every ready service order. No schedule position enters a measurement.

The experiment keeps the finite screen, contacts and signed probes. Agreement on copies follows from delivery. Independent indexed draws, two journals, the matching function and later pooling are apparatus choices. No maximum-randomness argument selects that memory or the new probes. The reference law, its scorecard and its quantum interpretation are unchanged.

## 2a · Observer measurements

The [reader](reader.py) traverses earlier receipts starting from the named journals. It compares copies and computes the marked releases in the past of each entry. A tie among three first arrivals cannot yield a pair. The [independent calculation](replay.mjs) uses contact distances. A publication starts at its author. A comparison reaches a writer at the smaller of the two distances from its participants. The second release must arrive strictly before the third. For a common witness its entry must also have enough remaining contacts to reach both readers by their respective last growing entries.

The planned census uses every five among twenty addresses, 15,504 choices per booking. Each cell below counts choices yielding all ten pairs in pooled books. The first two seeds informed the design. The four others test the prescribed address rule on further settlements.

| Homes | Source | 321 | 881 | 43941000 | 43941001 | 43941002 | 43941003 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | Publication | 510 | 58 | 34 | 7 | 584 | 853 |
| 20 | Comparison | 548 | 186 | 53 | 15 | 527 | 762 |
| 80 | Publication | 5,561 | 4,738 | 5,949 | 6,533 | 3,938 | 5,200 |
| 80 | Comparison | 4,884 | 4,407 | 5,792 | 6,460 | 3,204 | 4,612 |

Every parallel control gives zero. The choices overlap. The address sets differ across sizes. The counts give no independent sampling error or continuum extrapolation. Changing the fresh draws changes the signed pages while leaving all pair counts unchanged. The effect comes from the earlier contact verdicts and the supplied memory separation.

## 2b · Shared events

A shared event is the same address and position in the two histories. The count of distinct pairs in this intersection is the stronger test. The pooled column uses the union after all writers finish.

The [original panels](PLAN.md) were chosen using the original 80-home verdicts at seed 881. Both new draws reproduce the forecasts about publications. Including everything the questioner already learned changes the answer for the earlier comparisons.

| Sources | Reader addresses | Publications, shared / pooled | Comparisons, shared / pooled |
| ---: | --- | ---: | ---: |
| 8 | 99 and 130 | 25 / 28 | 21 / 22 |
| 10 | 136 and 140 | 33 / 37 | 30 / 33 |
| 11 | 109 and 111 | 38 / 42 | 29 / 32 |

The [follow-up](CONTACTS.md) selected new panels using the two possible starting points. Both readers' homes are clear of **both** ends of every marked comparison. The prediction uses the earlier v1 contact verdicts. The signed settlements test this calculation on two new draws per booking.

| Seed | Comparisons | Reader addresses | Shared | Pooled | Orientable genus lower bound, shared / pooled |
| ---: | ---: | --- | ---: | ---: | --- |
| 20261224 | 8 | 83 and 89 | 25 | 28 | 2 / 2 |
| 881 | 11 | 56 and 143 | 38 | 40 | 2 / 3 |

The last column uses $m\le3n-6+6g$, conditional on interpreting every pair as full causal reachability. Place each independent comparison on its contact, with an arrow to each endpoint journal. Two exchanges across one contact can use parallel arcs. Subdivision preserves the drawing, so the minor bound still applies. A writer might record only selected channels of a larger world. The experiment establishes the dependency test on its stated channels.

### A surface alternative

Use the cyclic contact order inferred from the original signed prefixes. A circuit of a face switches the starting journal exactly when an odd number of its contacts exchange journals. Renaming the journals at one home changes two incident matching bits on the circuit or none. It leaves this parity invariant. The replay also changes the names at every third home and transports the releases with them.

Let $B$ count odd faces. If $B=0$ every circuit on the sphere has even parity, and a consistent choice of names gives two separate sheets. Otherwise the contact graph on journals is connected. Each even face lifts to two circuits and each odd face to one of double length. Following the lifted cyclic orders and capping the circuits gives an orientable surface of Euler characteristic $2V-2E+2F-B=4-B$. At seeds 20261224 and 881 on 80 homes, $B$ is 18 and 28 respectively. These give drawings on surfaces of genus 8 and 13. They prove neither minimal genus nor a metric realizing the records.

### Can the forwarded pages themselves supply every route?

The [test of copies](test_packet_paths.py) goes back to the incoming packets before the listener drops duplicates. Trace the **same origin seal** through fresh sends, branching backwards whenever several senders supplied it together. Include the author's seal and the questioner's seal separately. An earlier parent reference can carry a dependency even after the writer stops forwarding that payload.

Two retrospective choices give all ten pairs in the readers' common past. Both fresh draws agree. The two readers in each case are neighbours.

| Seed | Comparison addresses | Reader addresses |
| ---: | --- | --- |
| 20261224 | 2, 9, 11, 43, 62 | 0 and 7 |
| 881 | 1, 11, 44, 48, 56 | 2 and 41 |

Each reader sees six packets per tag, one from each combination of two origins and three incoming contacts. These exhaust all sends because a neighbour forwards an origin just once, including any send on the last check for growth. Here each packet has one chain of senders. Fix a path for each contact, reversed on the return trip, with the comparison on that path and stationary waits. Start both paths at the author by including the crossing to the questioner when needed. This adds the same initial half-contact to both paths, cancelling the reverse half on the author side. Cancel immediate reversals. **All six paths reduce to one for each tag at each reader.** At seed 20261224, tag 11 reaches 0 along the reduced path 11, 14, 13, 2, 7, 0. For a control, the same reader can trace ten chains for tag 3 and retains four different reduced paths. Different paths can still agree under further deformations.

On any surface with full causal exclusivity the [five-source argument](../../../evaluation/universes/FIVE_IMAGES.md) requires at least two tags with multiple route classes. Thus in this fixed drawing even the complete payload traffic fails to represent all the required classes. This excludes one way to read out propagation. A forwarded reference, a physical signal on another channel or a different mapping of contacts could give other routes. Counting optical images still requires a calibrated detector. No identification of three spatial dimensions, proper time, gravity or particle mass follows from the pair counts.

## Replay

From the repository root with the model requirements installed, point `LDC` at [the Collider checkout](https://github.com/muellerberndt/large-defect-collider/tree/90b2466781e78db6ae7ede7be553e1c8151d2940). Use

```sh
python -m model.candidate_laws.janus.signed_delivery.trial
python -m pytest -q model/candidate_laws/janus/signed_delivery model/candidate_laws/janus/test_five_sources.py
node model/candidate_laws/janus/signed_delivery/replay.mjs "$LDC/docs/kernel"
```

[Python](trial.py) checks every delivery, three service orders, the base digests, the signed new pages and both journals' histories. The separate replay checks the [pinned kernel](../pinned.mjs), v1 receipts and fresh answers. For the second journal it retains the initial direction with a straight first request. Its independent distance calculation tests the count predictions. Only Python runs the added journal service.
