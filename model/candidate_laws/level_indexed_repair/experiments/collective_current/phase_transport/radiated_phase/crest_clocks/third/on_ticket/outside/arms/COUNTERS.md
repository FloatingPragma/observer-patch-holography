# Two local counters date the same first news

**Observer 0 can predict the reading at a second receiver on the complete Level 202 chart.** The instrument counts pulses from a separate payer. With the stated local preparation the two counts agree for every starting direction and every fixed receiving priority. The possible readings are one, two and three. The native runs below use the bounded chart. The result on the whole sphere is a finite implication from the verified contacts.

This is level-indexed repair v0.1. The final law remains open. The pilots are supplied. The readings give a relative calibration of these instruments. Converting either reading into physical proper time remains open.

[Original plan](PILOTS.md) · [Competing delivery](ROBUST.md) · [Intake comparison](INTAKES.md) · [Earlier return experiment](CYCLE.md)

## 2a · Preparation and first attempt

Use the [frozen Level 202 chart](../../../../../../../../../data/L202-321-equal-stock-original.npz), SHA-256 `e5d72bb2418905261940c7cfcdf4a6c0548b8853fa45bbcbca634c82bbff833a`, placement 1. The numbers below are local register names. Give one unit to each working station and twelve extra units to each of 3, 5 and 23. Initially mark 3 with bit 1, 8 with bit 16, 5 with bit 2 and 23 with bit 4. No grants or marks follow.

* Observer 0 counts payments from 5. Observer 10 counts payments from 23.
* Each looks for the first receipt of bit 1 and the first receipt of bit 16.
* Initially require both receipts to come from 3. Count pilot payments strictly between the two entries. Use 0's number to predict 10's.

On seeds 31000 and 31001, with the [specified orders](PILOTS.md), the first door at 8 predicts both readings. The short settings and the longer test all agree. The table gives increases in total receipt count separately.

| First at 8 | Both pilot counts | Total receipts at 0 and 10, seed 31000 | Total receipts at 0 and 10, seed 31001 |
| --- | ---: | --- | --- |
| 3 | 1 | 2 and 2 | 2 and 2 |
| 21 | 2 | 5 and 5 | 4 and 4 |
| 19 | 3 | 7 and 7 | 6 and 7 |

Switching off either signal bit preserves the earlier receiver entries and removes the reading. With the two writers unmarked and 3's extra supply removed, each pilot still makes its first twelve payments in four turns. Removing the extra funding at 23 alone gives zero there in all six comparisons. The first reports still arrive on the same ordinals from 3. At 8 the initial direction inserts zero, one or two payments to other neighbours before its first reply to 3.

### Where the reader fails

On seed 31001 start 8 toward 19. Change just the first door at 61 from 88 to 38. An extra payment back to 38 lets 21 hear from both 8 and 38. The news from 8 can now reach 10 through 21, 38 and **the pilot 23** in the same intake as the copy from 3. With 23 first, 10 must refuse the original reading. Reversing the local priority restores the reading of three. Both copies are genuine. Processing order determines which counts as first.

A hardware control changes one starting door, 21 toward 8. This prevents the shortcut in all eighteen comparisons with three starts at 8, three directions at 61 and either local order at 10. The [finite check](robust.py) also establishes unique first copies with 19 toward 34, 21 toward 8 and 38 toward 61. Apart from the selected start at 8 this leaves 6422 other starting hands free.

## 2b · A count that admits either messenger

Keep the first receipt of each bit, whoever paid. Group consecutive incoming entries in one book into an intake. Every working register retains one unit, so any intake forces an issue at the next opportunity. Thus separate intakes cannot merge in this reader. Count pilot receipts from the first intake containing bit 1 **inclusive** to the first containing bit 16 **exclusive**. This rule makes no claim that receipts within an intake have the same physical time.

The [reader](intakes.py) needs one observer's book and the pilot's name. It never uses the starting doors. The following prediction for that reading uses them to explain what the instrument does.

| First door at 8 | Additional condition | Count |
| --- | --- | ---: |
| 3 | Any | 1 |
| 21 | Any | 2 |
| 19 | 19 starts at 8, or 38 starts at 21 and 21 starts at 8 | 2 |
| 19 | Otherwise | 3 |

On the [81 new openings](INTAKES.md), observer 0 predicts 10's reading on every comparison. The counts of one, two and three occur 27, 38 and 16 times. The entry reader had 76 agreements and five refusals at 10. Two refusals concerned a reading of two and three concerned a reading of three. Both readers keep all their original entries. The intake reader also agrees on the twenty shortcut tests. These are counts of controlled settings. They are probabilities only for a specified sampling rule, for instance independent uniform choices for the four doors.

### Proof from the early messages

Use the alternating service only to prove what the readers must see. Stations 3, 5 and 23 each have enough to pay every neighbour on each of their first four turns whatever they receive. Hence each reader has an uninterrupted sequence of intakes with one payment from 3 and one from the reader's pilot. The first payment from 3 carries bit 1. Count how many payments 8 receives from 3 up to its first issue back to 3.

1. Initially only 3 funds 8. The first reply can go straight to 3 or take one or two steps around the door list 19, 21, 3. At least one more payment from 3 arrives on every subsequent turn in question.
2. With a start at 19, a second receipt alongside 3's next payment lets 8 pay both 21 and 3. The only possible extra payers are 19 and 21. At this stage the only funded neighbour of 19 on that side is 8. Station 21 can get a unit from 38, funded by 23. Thus an extra payment reaches 8 exactly in the two cases in the third row. Without one it pays 3 on the third turn.
3. No shorter path can spoil this count. Through the fourth intake at most six payments can carry bit 16 from 8. The only simple route of at most six legs to either receiver that avoids 3 is 8, 21, 38, 23, 10. Starting toward 3 beats it. Starting toward 21 lets this four-leg route at most tie the direct report in the third intake. Starting toward 19 delays payment to 21 by at least one turn, so the route cannot beat even the fourth intake. Removing a repeated vertex can only shorten a path. A detour returning to 8 uses at least two extra payments. Thus 3 always carries the bit in the first intake that has it.

The [independent calculation](robust.py) retains possible local holdings, next doors and the two relevant bits. For each of the 81 settings it starts every other hand in all three positions. At each service it takes the union of possible issues on each door, then every combination at the receiving station. This forgets correlations and can admit impossible histories. By induction it contains every actual history, since the transfer count uses only holdings and the door and the two bits propagate by union. Priorities can reorder a batch but cannot change that union. The checker requires the first bit from 3 on the first intake, the second from 3 on the predicted intake, no earlier copy and a pilot payment in every intervening intake. All tests pass even with the extra possibilities. No other door choice or fixed permutation of a valid receiving list changes this count.

### Scope on Level 202

The [address check](full_chart.py) verifies the 162 working registers within eight contacts of either reader. Their three ordered doors agree with the [complete chart](../../../../../../../../particle_identification/sphere202.py) and none of their homes is a collector. The second reader has full register address 2⁴⁰⁵ + 6. The bounded reading uses compact register 10.

The initial paying stations are on the odd lane. The first even service is silent on this preparation. Through the fourth intake only seven successive transmissions can affect a reader, so the calculation can restrict itself to 125 registers within seven contacts. Even if other stations beyond the checked eight contacts could pay from the first service, the first eight services allow at most eight transmissions. Hence the same early readings follow on the complete sphere with the stated local opening and ordinary settlement. No simulation of the whole sphere or prediction of its later traffic is used.

### What the calibration means

For this preparation one pilot period at 0 predicts one at 10 over the three measured spacings. The two sides use separate counters. The equality is of recorded pulse counts. Moving a receipt date a little within the same interval between pulses need not change its book or either reading. The counters also use the same local repair rule. An independent duration standard carried through a change in motion or loading remains an open test.

## Replay

Run `python -IBS pilots.py`, `python -IBS robust.py` and `python -IBS intakes.py`. With native dependencies run `python -IB pilot_runs.py`, `python -IB robust_runs.py`, `python -IB intake_runs.py` and `python -IB full_chart.py`. All native openings settle under opposite enumerations and agree with the scalar service. The readers pin the uncompressed bytes.

| Stored archive | SHA-256 |
| --- | --- |
| [Pilot controls](pilots.json.xz) | `bbb264994dbcb42059877b33a28c01250e9b32b84a30853a7b39fb2d106019e6` |
| [Competing messages and chart](robust.json.xz) | `1aaf5e6834f8d5a68b01f544bfd0a3ce7ce19cdd0b5a0e4ecbb520830eac51ed` |
| [New openings](intakes.json.xz) | `768f47d8e8ddd2b6cfcfc210fe187a3994aea1db5ed1f9adf921d22a3db51beb` |
