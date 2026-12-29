# Which branch changed the outside reading?

**Observer 123586 distinguished two ways of adding one unit at
the same meeting.** In one case it counted three receipts and
then two. In the other it counted three and then three. The first
payments from the meeting were identical. The next ones exposed
the difference.

This is level-indexed repair v0.1. The final law remains open.
[Predictions](CROSSING_PLAN.md) · [Local books](crossing.json.gz) ·
[Acquisition](crossing_run.py) · [Reader](crossing.py) ·
[Clock comparison](CADENCE.md)

## 2a · Why does the second response matter?

Two arms meet at Y on the [ordinary passage](JOINT.md). Their last
senders D and E each receive two payments, have nothing left to
spend from earlier receipts and last paid Y. Both will skip Y.
That leaves only Z to pay Y. Use the three known openings and
local credit cuts in the plan. Add a unit on D, E or both just
after their short intakes. Alternatively leave D and E alone
and add the same amount at Y just after its lone receipt.
These grants are supplied laboratory controls. A register
reads only its own copy.

With no prior reserve, Y first pays one, two or three doors as
the amount added goes from zero to two. The same doors get the
same ticket numbers for either placement. On the next intake,
D and E each receive both other payments. An unfunded arm
will pay Y first. A funded arm now has Y last and can pay it
only if Y just paid that arm. Z pays Y again throughout.

On seed 83405 the order of the first three doors at Y is E,
Z, D. Funding D alone thus opens a gap on the way back. Y
has already paid E and Z. Its next two payments go to D and
E, missing Z. Supplying the unit at Y instead leaves both
arms ready to pay Y first. Now Y pays all three.

## 2b · What gets through to Z?

Each entry gives **the number of payers at Y on its second
intake**, then the two successive counts at Z. Parentheses
denote two distinct intakes. Z has no grant. In each short intake
at Z only Y is absent. Both outside contacts pay throughout.

| Placement | 83402 | 83405 | 83403 |
| --- | --- | --- | --- |
| Ordinary | 3 (3, 3) | 3 (2, 3) | 3 (3, 3) |
| D | 3 (3, 3) | 2 (3, 2) | 3 (3, 3) |
| E | 2 (3, 3) | 3 (3, 3) | 3 (3, 3) |
| D and E | 3 (3, 3) | 3 (3, 3) | 3 (3, 3) |
| One at Y | 3 (3, 3) | 3 (3, 3) | 3 (3, 3) |
| Two at Y | 3 (3, 3) | 3 (3, 3) | 3 (3, 3) |

All 18 matched. On 83402 the first order is Z, D, E. The
short response misses D, so the outside reader misses the
effect. On 83403 two units in reserve let Y pay every door
immediately. The settings share their earlier histories.

For the second count at Z on 83405, the joint response minus
the two single responses plus the ordinary reading gives
$3-2-3+3=1$. The matched local funding comparison gives
$3-2(3)+3=0$. On the first count both contrasts give −1.
Adding the two counts loses the joint contrast on the arms.
The ordinary and D runs then both read five.

**A second contact.** On all six copies Z starts at credit
150 and sends tickets 51 and 52 to 129317. That register
records them in intakes ending at 153 and 156 and answers
immediately with tickets 51 and 52. Z receives the replies
at intake ends 152 and 155 on the ordinary copy, 153 and 155
on D, and 153 and 156 otherwise. Two matched returns can span
different receipt counts. Equal physical durations would need
a calibration.

The response distinguishes the histories of two preparations.
Cyclic service and the local supply explain it. Neither a binding
force nor a shared particle identity follows. The comparison
identifies no charge, spin or rest energy.

## Replay and domain

Use Python 3.11 or later here. Run `python -IBS crossing.py`.
With NumPy and a C compiler, `python -IB crossing_run.py`
repeats the 36 settlements. The uncompressed archive has SHA-256
`06fbd72dd1543713b34240971bb42d8898e02e9b00ef1e32bbd321a4f54cb53f`.

We kept the stock-four ordinary openings, physical addresses
and receiving order of the [earlier windows](JOINT.md). We
settled radii 110 and 114 around the meeting home with independent
work reversed. The six records on each setting agreed through
five half-services after the common cut. The ordinary words also
matched the earlier archive. The latest endpoint was 105
half-services from opening, within two contacts of the centre.
The [locality certificate](joint_sphere.py) covers every required
contact from Level 9 through 202. This proves transfer of these
prefixes for matching local hands and grants. It leaves larger
distances and later histories open.
