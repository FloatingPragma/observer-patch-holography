# The first receipt predicts which fourth receipt comes first

**2a and 2b · level-indexed repair v0.1 · complete Level 4 sphere.**
A single bit delivered to 5357 predicts which of two observers
receives a fourth payment first **if both receive one**. It works
in all 107 comparisons with a fourth pair. In 48 more, neither
station receives a fourth payment. Even moving all five labels
cannot settle that second question from the stated local inputs.
The final law remains open.

[Forecast](LOCAL_PLAN.md#can-a-native-label-bring-the-missing-information)
· [Native records](labels.json.gz) · [Capture](acquire_labels.py)
· [Independent replay and exclusion](labels.py)

## What the observer measures

Use the [155 launchers](LOCAL.md#what-a-third-observer-predicts-and-where-it-fails)
with one unit available for a pulse. A is 5357 and B is 5521.
Placement 3431 puts label five at 5616. It was chosen for that
purpose. Keep seed 1477, one initial unit at each worker and the
same working contacts. Read **only the fifth label bit on A's
first receipt**. The forecast needs neither the launcher's name
nor a message telling A that B has been paid.

| At A on receipt one | Forecast for the fourth pair | A first | B first | Neither fourth |
|---|---|---:|---:|---:|
| Label absent | A first | 51 | 0 | 13 |
| Label present | B first | 0 | 56 | 35 |

**Why the bit reads the first order exactly.** B receives first
from 5616 on this panel. That station's first issue goes straight
to B. Every subsequent payment on the single chain passes along
all labels encountered so far. The bit cannot reach A before
that first payment to B. Once B has been paid, it must reach A.
This argument uses the one live payment and the stated initial
door. The later reversal and return of the order are separate
observations.

The first three payers at A are 5358, 5368 and 5290, and those
at B are 5616, 5160 and 5526. The third pair has the opposite
order to the first in all 155 cases. When a fourth pair arrives
both thirds precede both fourths. The fourth order repeats the
first. Hence with a stationary comparison the same bit predicts
which independent clock would give the larger [fraction from
one to three out of one to four](LOCAL.md#what-must-an-independent-clock-show).
An absent bit predicts the larger fraction at A. A present bit
predicts it at B. No physical duration was measured.

## Which results transfer?

The payment orders on the original panel were known before
placing the label. Muting label five preserves every signed
posting apart from that bit. At placement 340 the reverse test
reads the fifth label at B, originating at 5358. It identifies
the earlier A in the same 64 cases. The first door of 5358 goes
to 5355, so the direct argument for 5616 does not apply here.

**Changed preparation.** Before running the new trials we chose
a 20-payment purchase from 5470 that touched all 155 original
routes but neither two-contact region. Buy that unit, clear,
then launch at the same sites one at a time on separate copies
of placement 3431. All 155 pairs of payer triples survive. The
table repeats exactly. All 155 payment chains change length.
In all 107 continuing cases even the path between the first and
last visits to the two observers changes. Their joint receipt
order stays the same. This tests a changed preparation with the
same launchers. It supplies no independent sample of launchers.
Avoiding both neighbourhoods leaves the first door at 5616
unchanged. The same proof of the bit therefore still applies
whenever the payer triples survive. This is a limited test of
the later order and survival of the triples.

The native service checked both traversal orders, both receipt
priorities and the mute control on all three panels. The replay
independently checks the two signed bytes of every internal
payment, its door and its payload from the opening. The last
payment to collection has only an issue.

## Why the same method cannot predict continuation

On the original unprepared panel allow **any** placement of the
five labels that keeps the contacts fixed. Give A and B their
own full records up to their respective third receipts, including
every received mask, page and carried reader count. Do not give
them the grant identity or outside reports. Require an exact
answer as to whether they will receive fourth payments.

On Level 4 the [opening](../../opening.py) puts at most one label
on each base face and only on lane zero. Register $v$ belongs
to face $\lfloor v/512\rfloor$. For each of six receipts the
possible contributors to its mask are exactly the even registers
visited earlier on the path. Compare those sets for each pair of
launchers below. The last column takes the union of the six
symmetric differences.

| Both fourths | Neither fourth | Faces reached through the third pair | Label locations distinguishing a mask |
|---:|---:|---|---|
| 5550 | 5545 | 10 | 5416, 5450, 5456, 5460, 5486, 5494, 5496, 5498 |
| 5573 | 5410 | 10 and 11 | 5438 |

In the first row at most one label can have been encountered.
No pair page can be formed. To distinguish these launches a
label must occupy one of the eight listed sites on face 10.
But neither path in the second row has reached **any** of those
eight sites by the third pair. Thus only a face 11 label could
be present there. Again no pair page can form, and that label
cannot distinguish the two records. No path in the table has
visited either designated reader by the cuts. Incoming names,
outgoing doors and local counts agree within each pair.

Consequently at least one pair remains indistinguishable for
every such placement. This exclusion concerns the two local
histories through receipt three. An additional report, a different
preparation or a later reading can change the question.

Run `python -IBS labels.py` here. With the native service repeat
`python -IB acquire_labels.py`. The decompressed SHA-256 is
`d9e7f5da38922afa9bf877342da895092f1f60b7d06ec0a0e83d5d9cec9771bd`.
