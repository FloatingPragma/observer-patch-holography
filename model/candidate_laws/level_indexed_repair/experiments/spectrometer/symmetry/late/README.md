# Can another observer still read the turn?

**Two old receipts identify the full message. After one common block
even the combined new traffic contains no trace of it.** This is a
test of a proposed pulse apparatus on [level-indexed repair v0.1](../../../../SPEC.md).
The final law remains open.

The [five-level code](../../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L540)
gives the weak pair a different response to the two orders of a pair
of commands. Can a payment at a gateway implement that operation?
We asked for a sign **after** the commands ended. We let the experimenter
choose which sign to ask for at that point. All readings here are local
counts or agreed contacts. No visit duration or proper time is supplied.

[Three observers can recover the full order](UNCUT.md) by
matching each payer's spending to Ada's incoming receipts.
That comparison works even after stripping the laboratory's
timing marks from their books.

[Two direct readers](direct/README.md) can also recognize the
commands and predict the next exchange. On ordinary openings
the [other working observers](direct/EXTERIOR.md) can reconstruct
either reader's ordered contact book. That comparison distinguishes
missed arrivals from changes in the number of receipts per intake.

[Plan](PLAN.md) · [Proof and doublet prediction](BOUND.md) ·
[Extra memory test](FRAMES.md) · [Equal frames and the seven-value control](MATCHES.md) ·
[Earlier three-port test](../../../particle_identification/propagation/paid_returns/sign/FACE.md)

## 1 · Substrate

Settle a complete sphere with placement one and four units per worker.
Fund only the neighbour of 0 on side 0 for A or side 1 for B.
Give it three units and clear the whole sphere before the next letter.
That neighbour pays once through every door at its first opportunity.
It gives 0 its first new receipt. The donor pairs are (3, 11) on
Level 0 and (9, 7) on Level 1. The second donor is Bea.

Prepare the books with repeated AABB blocks according to the plan.
That block acts as the identity in the proposed code. Give each
message the same total funding. On separate copies ask AABB or
BABA either immediately or after a common AABB. No other intervention
depends on the message. We tested both priorities and reversed the
work on each independent set. The table holds for both choices of
each. Preparation counts blocks, the other entries count receipts.

| Level | Seed | Preparation | First at 0 | Fourth letter at 0 if A first / B first | End (0, Bea) | After block (0, Bea) |
| --- | --- | ---: | ---: | --- | --- | --- |
| 0 | 109011 | 8 | 257 | 267 / 270 | 282, 249 | 302, 267 |
| 0 | 109012 | 8 | 252 | 267 / 266 | 281, 248 | 300, 265 |
| 1 | 109011 | 3 | 662 | 685 / 685 | 705, 696 | 737, 725 |
| 1 | 109012 | 3 | 660 | 685 / 685 | 707, 698 | 734, 722 |

## 2a · Observer measurements

At 0 read the first payer. Use that result to choose the credit of
the second reading from the table. The two alternating messages
calibrate these appointments. The other two test them.

| Message | Two payers by side | Requested signs for AABB, BABA |
| --- | --- | --- |
| BABABA | BA | +, + |
| BABBAA | BB | −, + |
| ABAABB | AA | −, − |
| ABABAB | AB | +, − |

These old records answer either question perfectly with a lookup.
So a high score with access to the preparation book would be easy
to obtain without a coherent pulse.

One distinction even reaches a **new** receipt. On Level 0 with
seed 109012, ask AABB immediately. At credit 282, 0 knows Bea's
credit 246 for B first and 247 for A first. Both priorities give
the same difference. Looking only at payers and source labels
would miss it. In the other six settings even the dates agree.

## 2b · Shared events

After one intervening block, for each question all four messages
give identical new packets throughout the network. The comparison
includes the sending door, receiving slot, local counts, labels,
pages, carried dates, direct echoes and the reported dates after
each receipt. We matched each directed payment between workers to
its counterpart in order. The collector supplies no such witness.
The experimenter sets the cuts. Agreement on contacts gives no
independent clock calibration.

A reader limited to the new records answers a uniformly chosen
question on a uniformly chosen message correctly **1/2** of the
time. These are exact finite comparisons with no sampling error.
They give no frequency estimate for other openings. The
[bound](BOUND.md) explains why allowing even one surviving choice of
service lane cannot attain the proposed doublet score of **0.83024**.
An [orientation computed from the old words](FRAMES.md) restores
order information, but fails a separate calibration test.
The comparison leaves open a retained probe with different dynamics
and the identity, charge and mass of any excitation.

## Reproduce

Run the following here with assertions enabled, NumPy and the law's
native build dependencies. The first two commands regenerate the
archives in memory, compare the two work orders and require byte
equality with the uncompressed evidence. The other commands read
saved books or calculate the predictions.

```sh
python -IB capture.py
python -IB larger.py
python -IB read.py
python -IB questions.py
python -IB frames.py
```

[Capture](capture.py) uses the [ordinary service](../../../../service.c)
and [continuation](../../../../continuation.py). [Read](read.py)
reconstructs the small-sphere reports by matching local books with
queues on directed contacts, without scheduling the repair. Capture
compares that reconstruction to the native reports at the forks.
[Level 2](larger.py) retains just the readers and their neighbours
for the separate frame test. Bank fingerprints are replication
checks. They never enter the answer.

SHA-256 of uncompressed JSON, in archive order

* [Levels 0 and 1](questions.json.gz) `9c3ca15b381c73043362e4acf17468c9109ad0def6fc62155fe506449e62641d`
* [Level 2](larger.json.gz) `71b728f52e992b1a9b93b5d7cd17d9abf4744498d91831fcff913784caa45518`

[Tests](../../../../test_late_pulses.py) also alter a label and
delete a receipt to check the readers.
