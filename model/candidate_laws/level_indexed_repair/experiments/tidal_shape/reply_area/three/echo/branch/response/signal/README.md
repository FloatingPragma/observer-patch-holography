# Observer 18 predicts the next thousand readings at 8

**2a and 2b · OPH-09 and OW-27.** A small paid experiment at 18 predicts when a change beyond it first affects 8 on a different copy. At the same work distances that difference can first appear at mark **64 or 137**. The prediction also gives every intervening reply and continues through mark 1,000.

[Replay in the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=probe-delay) · OW-27

## What they compare

Keep the [bounded Level 202 apparatus](../README.md), seed 1477, one resident each and 300 extra units at S (19 or 21). Use both receipt priorities. The variable outlet of 18 leads to the collector or to the first one, two or three workers of 35–56–83. Try all opening doors at these workers. This gives $1+3+9+27=40$ choices per payer and priority.

After clearance take two copies.

1. Fund **18** one unit at a time for 27 trials, clearing between grants. Count its issues before the probe. For each dispatch through the variable door during the probe write 1 if a receipt follows on that grant, otherwise 0. These are the only varying inputs to the [forecast](predict.py). With one surplus unit and one connection to the branch, any return must come through the same door.
2. Give **S** an additional 3,000 units together. Release ordinary service with no further grants. P (observer 8) counts receipts from S starting at this release. At each intake close P records whether A (observer 3) also paid. Compare this sequence with the empty-branch control. A change concerns the arrival count. It need not identify one particular payment travelling all the way from 18.

| Earlier issues at 18 | First two probe bits | First changed A reply at P | Choices |
|---:|---|---:|---:|
| 4 | 00 | None | 1 |
| 4 | 10 | 64 | 13 |
| 4 | 01 | 137 | 9 |
| 6 | Either 10 or 01 | 6 | 17 |

The first three rows give identical earlier journals at P, A, X (observer 0) and Y (observer 7), yet 13 distinct later sequences. The last row already differs in the earlier journals. All 160 predictions match all 1,000 marks. The choices and deterministic replays share data. The probe and signal are on matched copies. No delivery of the forecast before the event is assumed.

## Why the order matters

The fixed contacts, door cycles and initial choices outside the variable branch are supplied. At the first clearance, replace 18 by an exit and insert its recorded number of issues along its known cyclic doors. This gives the same final doors elsewhere. Indeed one may make all these inputs available up front and still replay the other stations’ original issues legally. Any two clearing orders have identical issue totals. Just before a station would first exceed the other order’s total it has received at most as much as in that order and has no surplus. The [reader](read.py) checks the resulting core against each full release.

During the signal S can complete at least 1,000 turns. Only A and S pay P, at most once apiece per intake. Thus P clears each block on its next service. The alternating service rule gives one opportunity on each lane per S receipt throughout this comparison. The reader follows the known core in that order. The variable branch needs just the probe bits and this delay calculation.

* At 35 the cyclic order is exit, 56, 18. At 56 it is exit, 35, 83. Missing contacts exit. At 83 only 56 can receive a return. Thus a reply from 56 to 35 must be immediate on that entry. A detour to 83 would be followed by an exit at 56.
* Between two replies to 18, 35 pays the exit once and tries 56 once. If those replies are three probes apart the second came directly through 35, costing one P mark for the excursion. If they are two apart, 56 also returned on that trip, costing two marks. The first successful reply may cost either. Try both. They predict identical P readings here.
* Every allowed excursion ends within five directed contacts, including an exit. Both forecasts check a spacing of at least three P marks between dispatches at 18. Thus by induction each branch query starts clear and has the same answer as in the serial probe. Only 13 to 15 bits are needed per forecast.

**Control.** Returning every positive answer in one mark preserves the entire paid bit sequence. It first fails at mark 241 in 20 trials. With opening doors 0,0 at 35,56 it predicts an arrival at 241. P hears it at 242.

## Work and timing test different information

With just 35 present, opening door 0 versus 1 changes the first difference from 137 to 64. The reply fraction stays at $1/3$. The two settings restore all doors and give all sixteen identical [work counts](../README.md) at 29,778 units per buyer.

Conversely, opening choices 1,2 at 35,56 and 1,2,1 at 35,56,83 give identical earlier four journals, identical local payment words at 18 through all 27 probes and identical thousand-mark sequences. Yet the passive fractions are $3/8$ and $8/21$, giving the two different surveys at 77,546 and 14,490 units. The [longer calibration](../README.md) uses more information. No elapsed time per S receipt, handling time inside a service or metric interpretation of a work length follows.

Run `python3 -IBS read.py` to verify the [signal and probe books](books.json.gz). Run `python3 -IB acquire.py` with NumPy and a C compiler to [repeat both traversals](acquire.py), compare the expanded journal fingerprints and rerun the four purchase controls above in memory.
