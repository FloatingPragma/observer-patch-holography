# Two questions at observer 0 for the same eight units

**2a and 2b · Bounded Level 202.** Move one of three earlier payments from observer 38 to 23. Observer 0 can now choose between two experiments. Both cost eight units. In either experiment 0 pays the same neighbours the same number of times and gets exactly two payments back from each.

* **Give seven units, then one.** Both preparations give 0 the same twenty entries, in the same order.
* **Give five units, then three.** On entry 16 of this question, 0 **pays 5** in preparation A and **receives** in preparation C. Both answers are events. No one needs to infer an absence from a timeout.

These are direct responses of the original source to local funding. There is no second detector, common clock or signal of global clearance in this comparison. [Replay the questions](https://ldc.floatingpragma.ai/?view=openwave&experiment=local-phase) · [Payment books](live.json.gz) · [Check](live.py) · [Early forecast and work prices](FORECAST.md) · [What one bit does to the odds](ODDS.md)

[A later choice](late/README.md) also keeps 0’s entire earlier record fixed. With three units split in two batches, 0 can distinguish the two cases on entry five.

## How to ask

Use the [stream tree](../README.md) on the bounded patch, seed 1478. Each working station starts with one resident and 7 has an extra 80,000. Each station named below acts once at the close of the intake containing its own 520th receipt. In both preparations 19 gets two units. In A, 38 gets one. In C, 23 gets one instead. These are laboratory interventions on local clocks. The three units need not arrive together.

Count **all** of 0’s payments and receipts from one. Immediately after entry 87,706 add one unit at 0. Repeat until fourteen single units have been admitted. The successive lengths in 0’s book are

```
5  1  1  5  1  1  3  3  3  1  1  1  3  3
```

That brings 0 to entry 87,738. For the first question put in seven units here and one after another 19 entries. For the second put in five here and three after another 11 entries. Use separate continuations. These cuts are all at completed local issues. Only the published entry numbers and the question determine admission. The simulator checks completion afterwards. Changing service traversal leaves every stored book unchanged.

In the default order digits 0, 1, 2 mean payments to 3, 5, 7. Digits 3, 4, 5 mean receipts from those same neighbours. The space separates the two grants.

| Question | A | C |
|---|---|---|
| 7 then 1 | `2015201342012503142 0` | `2015201342012503142 0` |
| 5 then 3 | `20152013420 120513420` | `20152013420 120351240` |

Every row gives five, four and five issues and two, two and two receipts. On the second question the first fourteen entries agree. Entry 15 brings money from 7 on A and from 3 on C. **Entry 16, or 87,754 from opening, works even under reversed intake priority.** In that order the first fifteen agree and C receives from 3 at entry 16. A still pays 5.

## What the comparison establishes

The observations rule out a reader that predicts later responses solely from the fourteen probes and the first question. Matching even the whole reference reply and the frequencies on all six channels misses an accessible distinction. Counting an equal number of payments does not exhaust what 0 measures.

The equality concerns these **probe** records. A scientist retaining the earlier preparation book can already identify A and C at [entry 13,611](FORECAST.md) in the original priority. Order and cyclic routing give a deterministic explanation of the second answer. This is sensitivity to the relative timing of returns. A quantum relative phase, a Born probability rule and a relation to proper time remain open. A model that identifies preparations on all accessible comparisons must include the second question in that test.

## How we tested the prediction

1. On the [price trials](FORECAST.md#the-work-reading), eight batch purchases at 0 have identical six-channel counts under A and C. Each has a different fourth entry. This prompted the [one-unit forecast](PROBE.md). All fourteen serial answers agreed. A fifteenth unit at 7 caused one issue at 0 in either case. At 0 it caused two on A and four on C. This first test used a laboratory clearance signal. [Books](probe.json.gz) · [Replay](probe.py)
2. We calculated the equal-budget questions on all nine openings consistent with 0’s early record, before testing their native continuations. The whole ordered answer was single-valued for each choice, including after changing intake priority. We tested the forecast first with clearance between grants. [Books](questions.json.gz) · [Replay](questions.py)
3. We replaced clearance by the local entry cuts above. The [independent audit](audit.py) checks every entry at all workers, grant timing and the final totals. All eight local replies agree with the clearance trials. These are follow-ups on a known preparation. Only the earlier work forecast held out the opening.

Run `python3 -IB probe.py`, `python3 -IB questions.py` and `python3 -IB live.py` here. Add `--native` to each command to regenerate and compare both service traversals.
