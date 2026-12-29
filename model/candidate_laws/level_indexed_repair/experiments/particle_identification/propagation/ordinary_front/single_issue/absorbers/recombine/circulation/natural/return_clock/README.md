# The same work and the same two clocks, with a different return

Observer 3432 sends a payment to 3621 on its receipt clock at 1381 and gets the answer on 1382. In one preparation 3621 records **two intervening receipts**. In another it pays straight back. Both 3432 and the source observer 1582 keep identical local payment words across the two preparations. On separate copies, the same unit pays a job on every encounter with either observer. [Paired books](books.json.gz) · [Original work-priced flight](../README.md)

## What the observers can predict

**2a · Work and clock readings.** Start at observer 1582’s 802nd receipt in the freely settling seed-1480 bounded Level 202 history. This is the only surplus on the patch. Its next eighteen-contact passage from 1582’s receipt 803 to 3432’s receipt 1380 was identified and independently priced in the original experiment. Here both stations also bid for one ordinary job at **all six** of their encounters with the passing unit. At the station holding the surplus the job costs zero extra grants. At the other it costs one. A fresh copy is used for each bid. The scientific unit leaves without funding or a service gate.

On the original history 1582 receives the unit on **802, 803, 804**, and 3432 receives it on **1380, 1381, 1382**. Each station can forecast its third payout from its opening door and the number of returns. Observer 1459 signs the predicted third payout from 1582. Observer 3251 signs the one from 3432. The forecast and the work prices survive the two guide preparations below.

| Preparation | Signed contacts in successive 1582 returns | Signed contacts in successive 3432 returns | What 3621 records between receiving from 3432 and replying on issue 1297 |
|---|---:|---:|---|
| Original settlement | 6, 400 | 6, 22 | Two receipts, credits 1293 and 1294 |
| Extra unit released at 295 | 6, 400 | 6, 22 | The same two receipts |
| Extra unit released at 4849 | 6, 380 | 6, 2 | Immediate reply, zero intervening receipts |

**2b · Comparing the histories.** In the two additional preparations, hold the scientific surplus at 1582 while a single grant at 295 or 4849 makes exactly **103** ordinary payments ending in the collector. Neither calibration path touches 1582 or 3432. Every working holding is restored and their two books still match the original at release. The doors visited by the calibration unit can have advanced. The two sources were selected by comparing possible guide exposures on the enrolled chart. Both were then reacquired with the native service. [Acquisition](acquire.py)

After release the original work traverses the same eighteen contacts in all three arms. At its second encounter 3432 pays 3621. On the 295 arm, 3621 receives from 3432 at credit 1292, then from 3814 at 1293 and from 3810 at 1294. On the 4849 arm, 3621 receives from 3432 at 1294 and pays straight back. Its reply has the same issue number in both cases. All six endpoint work tests, all of 1582’s and 3432’s new own dates, marks and named partners agree. Their pooled local readings alone therefore give at most one correct exact classification in two equally enrolled arms. Comparing with 3621 resolves the difference. The contact totals measure the lengths of matched payment chains.

In all three preparations 3432 receives zero times between 1582’s first two encounters and three times between its next two. If 3432 supplies an uninterrupted uniform reference with period T across both intervals, the first 1582 interval lasts at most T. The second encloses three successive reference ticks and therefore lasts at least 2T. On this calibration its duration is at least twice the first. Conversely, equal 1582 periods preclude uninterrupted uniform 3432 receipt ticks over the two intervals. The observer records establish their own counts without assigning seconds to them.

## Can an entire undriven payment circuit repeat?

Take one isolated surplus on ordinary three-door repair, with three different door addresses at each working station, on a chart from which every working site has a path to a collector. Suppose it traverses the same nonempty closed sequence of directed payments twice consecutively. At every visited station its first door on lap two must equal its first door on lap one. Each such station therefore makes a positive multiple of three issues in lap one and uses all three of its doors. Every outgoing neighbour of every visited station lies in the visited set. This contradicts the route to a collector. Equivalently, the repeated lap would restore the surplus and all mechanically relevant doors at its beginning and forward it around the same walk indefinitely. Either argument excludes the proposed two laps on a terminating walk. The [Lean proof](ReturnClock.lean) checks the closed-door-set argument for any visited set, starting hands and positive per-lap issue counts.

The archives give a stronger empirical result for their own final walks. Every directed working edge was used at most once through final collection on all **six complete spheres** (Levels 0–5, seed 1477) and all **sixteen bounded Level 202 openings** (seeds 1477–1492). The theorem concerns immediately repeated whole circuits. A delayed repeat of an edge or a recurring reading at a coarser detector is compatible with the law. [Original final walks](../../../../../unprepared/README.md) · [Independent reader](read.py)

**OW-03.** The recurring payable encounters and the third-door predictions are records of the same mobile excitation. The experiment distinguishes a local return rhythm from the interval a third observer records during the return. A phase-sensitive reading of that excitation at rest, rigid against changes of guide and tied to independently calibrated time and energy, remains open. The standard 511 keV calibration in OW-02 concerns resting captures.

Run `python3 -IBS read.py` for the archive, and `python -IB acquire.py` in the law’s environment for native reacquisition. Run `lean +leanprover/lean4:v4.29.1 ReturnClock.lean` to check the circuit theorem.
