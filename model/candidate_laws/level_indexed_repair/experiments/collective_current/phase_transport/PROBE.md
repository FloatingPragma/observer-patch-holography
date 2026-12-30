# A stationary pair removes the first passing signal

On a prepared Level 202 window, register 65183 read two
signals. **Both downstream readers saw only the second.**
Remove either part of the target and both signals get
through. The target's own book changes on the first
encounter. A late signal on its own produces the same
change later.

This is an interaction of changes in payment order on
[level-indexed repair v0.1](../../../SPEC.md). The final
law remains open. The change is supplied through the opening.
Every subsequent payment follows ordinary service.
[First plan](PROBE_PLAN.md) · [Follow-up](TRAIN_PLAN.md) ·
[Reader](probe.py) · [Native runs](probe_run.py) ·
[First books](probe.json.gz) · [Longer trains](train.json.gz)

## 2a · Who measures what

Place a target and two probes on the [four stripes](PROBE_PLAN.md).
Each setting moves at most one unit and changes two first
directions. The positions of the probes determine their
order of approach. Keep the four possible targets, including
an empty one, separate from the probe settings. These are
the unrotated register addresses.

| Reader | Position | Whole Level 5 | Level 202 window |
| --- | --- | ---: | ---: |
| Target | (2,1) | 2046 | 65158 |
| Entry | (0,1) | 2039 | 65183 |
| First exit | (−1,−1) | 1941 | 65171 |
| Second exit | (−2,−3) | 1951 | 64143 |

Read each group of consecutive receipts by the sides
that paid. Require an issue to close it. The target's first
group identifies its setting independently of the probes.

| Target | First group | Prediction for both exits |
| --- | --- | --- |
| Empty | 02 | All entries |
| Left only | 12 | All entries |
| Right only | 01 | All entries |
| Both | 1 | Remove the first present entry |

For the pair, a group 0 followed by 12 replaces the usual
02 then 1 at the affected opportunity. In 48 two-slot
pair trials, the target identified the first slot in 24,
the second in 12 and no encounter in 12. These decisions
come from local books. The entry and target together
predict two other books. They need no issue schedule,
initial stocks or matching run.

## 2b · Two independent exit reports

Start at the entry's first receipt group or the second
exit's third. A single payer 0 means passage. Payers
02 mean no passage. Move ahead two groups per slot.

**Failed prediction.** At the first exit we initially
checked groups two and four for three payers. This failed
in 72 of 192 openings. The second exit gave all 192 answers.
An early passage replaces 2 then 01 with a single group
012. Looking at group four then misses the next opportunity.

The revised rule starts at group two. After 012 report
passage and advance one group. After 2 report no passage
and advance two groups. On the first books this recovers
the 192 decisions but uses knowledge of the failure.

**Fresh comparison.** Include all subsets of four probes
at four spacings on the same route. This includes every
three-probe selection. Both exits agreed with the two
upstream readings on all 384 openings. Of 768 incoming
signals 678 reached each exit. Of the 96 paired settings,
six had no incoming signal. The other 90 each lost one.
The target located the first encounter in slots one
through four in 48, 24, 12 and 6 openings respectively.
These are exhaustive counts on this design, including
rotations and priority changes. They give no estimate of
how often such a target forms on an ordinary opening.

### A clock comparison that survives missing groups

There is a shorter retrospective check on both sets.
At each listed local credit look at the **next entry**.
Here $j$ counts opportunities from zero.

| Reader | Local credit | Next entry on passage | Next entry otherwise |
| --- | --- | --- | --- |
| Entry | $1+3j$ | Issue | Receipt |
| First exit | $3+3j$ | Receipt | Issue |
| Second exit | $4+3j$ | Issue | Receipt |

The opposite responses at the two exits recovered the
same signal sequence throughout. At the first exit, 012
and the two groups 2 then 01 both cost three receipts.
At the other readers the pairs 0 then 12 and 02 then 1
also cost three. Thus the credit comparison tolerates
the very change that breaks a fixed group count. This
checks one relation between local clocks in the prepared
traffic. It supplies neither elapsed proper time nor a
rest-energy calibration.

## 1 · Why the first signal disappears

Use the [signed counts](LIFT.md). On the ordinary opening
the odd stripes receive 1, 2, 1 and 2. Sending these out
restores the even stripes with counts 2, 2, 1 and 1.
The next two transfers complete a repeat. These are
the addresses of the positive changes in the paired
preparation, calculated from the first and successive
doors. The index is a transfer in the calculation.

| Transfer modulo four | First path | Additional path |
| --- | --- | --- |
| 0 | (2,1) | (2,1) |
| 1 | (2,2) | (1,0) |
| 2 | (2,1) | (0,0) |
| 3 | (3,1) | (1,0) |

Both signs here are positive. At (2,1) the two changes
use successive doors and take different routes. They
meet there again after four transfers. Either single
setting alone follows the first path from transfer zero.
Their earlier books differ. Adding two copies of that
first path would miss the second route entirely.

The near probe has sign minus one. Its first four
positions from transfer zero are (1,2), (0,1), (0,0)
and (−1,−1). Each repeat subtracts (2,4). The other
probes begin one, two or three repeats further back.
They pass through (0,0) at transfers 2, 6, 10 and 14
when present. None meets the first path. The earliest
one meets the additional path there if it exists. Their
signed counts cancel. Thereafter the first path continues
alone and every remaining probe passes. This proves the
prediction by the ordinary cyclic payment identity.
The reader compares this formula with the local transfer
calculation and the actual lists of issues and receipts.

The [route calculation](ROUTES.md) explains why this
counterexample to separation needs a different background
from the two-stripe experiment. A stationary recurring pair
is possible. The pair is an apparatus prepared in repeating
traffic. The measured loss concerns a pattern in the
receipts. No stock disappears. Binding in free motion,
electric charge, spin and the identification of a
particular species remain open.

## Reproduction

Use the [regular discs](README.md#reproduction-and-limits)
and retain the 19 books through radius three. The first
experiment uses 12 transfers on Level 5 and the Level 202
windows, the longer test 20 on those windows. No cuts
within those prefixes go to the readers. The preparation
extends at least one full domain of dependence in each
case. Run both work orders, check settlement and compare
the prefixes at both window sizes. Require identical whole
Level 5 fingerprints. The formula reproduced every entry
of 3,648 first books and 7,296 subsequent books.

Run `python probe.py` for the readings and `python routes.py`
for the route enumeration. Use `python probe_run.py` and
`python probe_run.py --train` in the native environment
to regenerate and compare the uncompressed archives.
The reader checks their SHA-256 values.
