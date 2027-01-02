# Two settled changes buy one job at a remote receiver

[New test with both listeners fixed](TWO.md) · On opening 1744 each listener excludes every one-grant alternative, even counting the entire bid and probe together. One case passed all controls in 2,048 openings.

[Second listener](OTHERS.md) · In 31 of the 33 exact price tests another remote observer can attest the same saving on that very flight. This is a retrospective comparison.

**2a · OW-02, using free flights from OW-04.** On complete Level 0, two separate working sites can each save one unit of work on the **same** test at a third site. The detector, threshold, probe and full range of openings were [fixed in advance](REMOTE_PLAN.md). No vacant traps, guide edits or detector at either prepared site enter this test. A single preparation sets the 511 keV work unit. The joint saving is **two units**, equivalent to **1,022 keV** on that calibration.

[Survey and interruption](SURVEY.md) · [Native records](remote.json.gz) · [Independent replay](remote.py) · [Finite price proof](Exits.lean) · [Earlier apparatus](../../README.md)

## One experimental reading

Worker 16 counts payments during a single free flight. The job succeeds on its **third receipt**, whoever pays. The laboratory declares the start of the test and waits for clearance. No deadline or global time enters the measurement.

At opening 374, workers 32 and 37 have each finished ordinary settlement with one unit and collection as the next destination. Give either, both or neither one extra grant and let each grant clear. A funded worker issues **once**, to collection. It is at rest again. Its next working payment now goes to 21 or 26 respectively. These two changes have disjoint working neighbourhoods. The extra grant is gone. Only the funded site's next door and local record change among the workers. The laboratory did not choose the door. It selected sites after inspecting their original settled records.

On a copy a buyer may now give extra units anywhere. After clearance, launch one fixed probe from 1. During the probe, the receiver has no access to the sources or the admission history.

| Earlier preparation | Worker 16 with no extra bid | Least extra bid | Saving from blank |
| --- | --- | ---: | ---: |
| Neither | No receipt | 2 | 0 |
| 32 only | No receipt | 1 | 1 |
| 37 only | No receipt | 1 | 1 |
| Both, either order | 27, 5, 19 at credits 94–96 | 0 | 2 |
| Twice at 32 or twice at 37 | No receipt | — | — |

The two single readings vanish. Their **prices** are measured by asking what further payment makes the job possible. In the blank the probe stops at 37. With only 37 prepared the flight continues to 32 and stops. With both, one free flight of 110 payments reaches 16 three times before collection. No grant is added during the test. Counting a grant merely as recorded funding would miss both same-cost controls.

## Why these are the minimum prices

* From either single, the grant to the other site reproduces the winning continuation. Both orders give exactly the same signed probe books at all 38 workers. From the blank two such grants suffice. The prepared pair needs none. All successful paths from the missing-site bids finish at the same worker holdings and doors. The histories of preparation are retained.
* At 374, for probe 1, even the **combined** receipts of 16 during a one-unit bid anywhere and during the probe never exceed two. The checker enumerates every bidder, including 16 itself. Starting from all sites occupied, a service run spends only the excess and every working endpoint clears to one. With deterministic rotating doors and fixed total grants, [same_budget_counts](../../../../experiments/source_cone_geometry/free_release/ow26_closure/retained_source/shell_balance/Balance.lean#L122) fixes every working issue count. Fixed door order then fixes receipts by payer. Treat collection as a passive endpoint, which never issues. Hence even a different placement **in time** of that one extra unit, or counting some of its receipts toward the probe, cannot pay for the third receipt. This argument is for a fixed launcher.
* [four_prices](Exits.lean) proves the minimum table from the inequalities, measured winning completions and the two orders. Its inputs are checked on signed records. The named theorem concerns the finite pricing step. Identifying a saved unit with energy is the calibration.

## Every opening and failure

The pilot, opening 4, looked promising with receipts 0, 1, 0 and 3 at probe 0. A single bid at **16 or 24** bought the job. **The pilot failed.** It is outside the table.

The fresh survey uses Level 0, placement 1, ordinary priority, four units at each working register, seeds 128–383. The same 16 and the same threshold apply to every trial. Twelve of the 256 openings provide 19 eligible pairs. The other 244 supply no eligible pair. The first row uses **only probe 0**. The second includes it and every other launcher except the two selected workers and 16. The rows overlap.

| Survey | Pair falls short | Blank already succeeds | A single succeeds on its own | Cheaper bidder elsewhere | Exact 2,1,1,0 | Total |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Primary | 11 | 2 | 5 | 0 | 1 | 19 |
| All eligible launchers | 472 | 72 | 80 | 8 | 33 | 665 |

Classify from left to right. In 31 of the 33 exact cases, neither duplicate preparation passes. In 13 of 33, counting bid and probe together still excludes every one-unit bid. This stronger control was added after inspecting the results. Opening 374 above is an example from that subset.

**Primary result.** At 355 the earlier grants are at 32 and 35. Probe 0 gives 2, 2, 2, 4 receipts. On the pair 16 hears from 5, 27, 19 and 5 at credits 92–95. The duplicate controls give 2 and 0. Every one-unit bid cleared before the test gives at most two during the probe. If the extra grant is admitted simultaneously with the probe instead, 13 of 38 bidders can obtain at least three. The primary result requires the stated rest cut.

**Interpretation.** The operational object is a stationary change in a local payment response. All sites begin occupied and settle by the ordinary rule. Selection still uses a collector, a specific class of openings, externally supplied preparations and a specific job. Results can fail on other probes of the same pair. No universal energy functional, electron identification, inertial mass or physical clock rate follows. These additional receipts support the scoped anchored-work result on this law. The [existing proposal](../../../../../../../openwave/2/level_indexed_repair/PR.md) describes a different experiment and has no award.

## Reproduce

Use the first three readers offline. The next three commands re-acquire all the records with the native dependencies. The Lean file checks the implications for the prices, the interrupted flight and the measurement window.

```sh
python3 -IBS read.py
python3 -IBS hold.py
python3 -IBS remote.py
python3 -IB acquire.py
python3 -IB acquire_hold.py
python3 -IB acquire_remote.py
lean +leanprover/lean4:v4.29.1 Exits.lean
```
