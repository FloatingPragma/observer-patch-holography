# Can a clock be read before the rest of the sphere settles?

**On 10,562 of the 10,572 closed comparisons both groups have a
forward path to the answer.** On the other ten, one group does.
The earliest timed ticket can start a pulse whose phase takes
three values. A reader also needs to recognize an absent pulse.

The [native two-arm measurement](README.md) uses actual payments of
level-indexed repair v0.1. Here we separately ask which timing
information a local memory could accumulate on the [busy records](../README.md).
The [reader](pulse.py) adds phase annotations when comparing those
books. The original packets did not contain these annotations.
The calibration still uses repeatable contact and width delays.
Physical time and the final law remain open.

## 1 · What is available at each payment

The private group contains h, two neighbours called centres and their
four leaves. Each leaf has a single neighbour in this group. At each
site consume the local book in order. Match payments in each direction
by their ordinal. Use the first three issues after an intake, or all
if fewer, as immediate transfers. The station always keeps a resident.
An intake therefore causes a payment at its next opportunity.
A fourth issue before another intake counts toward the wire ordinal
and carries no pulse.

Arm a detector at an appointed incoming ticket from 0 to h. Its
ordinal is supplied. In the archived comparison 0 identifies tickets
that announced the same emission to two groups. Separate detector
copies can follow different appointments. No ticket from the second
group enters the first calculation.

## 2a · The clock rule

At the appointed intake the phase at h starts at zero. Each immediate
transfer carries the intake's phase or silence. An intake with no
active input is silent unless it is the launch. At a centre, copy
the arriving phase. At a leaf or h, advance the phase by one modulo
three. Compare every active input if several arrive. They must agree.
On an active return at h advance the local counter by the phase
difference modulo three, reading a zero difference as three. A silent
appointment gives no answer.

No step here needs a later ticket to reach back in time. Closing an
intake is visible at the next local issue. The local rule can update
on each receipt, check agreement and send its result on that issue.
The proof of equal phases uses the bipartite service only to verify
that two immediate paths between the same events have equal length.
It supplies no service dates to a reader.

## Why three active phases suffice

A path from launch to an active return at h alternates between a
centre and the odd lane. Count its length in two-transfer units.
Two such paths to one event agree in length because each immediate
edge advances one service opportunity. Each active arrival at h
therefore gives that length modulo three.

Consider any stretch of the path with three consecutive centre
visits. If the path changes centre, it has gone through h. Otherwise
it visits the same centre at three successive opportunities to pay.
That centre issues at least one payment on each visit. Among the
first three payments across those visits there is a payment to h,
since the door advances cyclically. These payments all carry the
pulse, since the path keeps the centre active. The returned pulse
can use a different branch from the path under examination.

Consequently there is at least one active arrival at h in every
three consecutive return opportunities up to any active endpoint.
In particular successive active readings differ by one, two or
three units, even if they came by different paths. Thus the residue
difference uniquely gives the increment. For an endpoint of the
starting width the calibrated interval is exactly the accumulated
count. If the width changes, an offset may remain.

The [solo arms](README.md) also supply a lower bound. Keep h's
ordinary entries and allow only one additional symbol on the first
return ticket, with no external timing information or prior
notification of the arm setting. The three lengths give identical
ordinary input. At least three distinguishable symbols are necessary
within this class. Two phases alias lengths one and three. This does
not prove a minimum for arbitrary instruments with extra contacts.

## 2b · What the two groups can compare

The retrospective circuit calculation on the 256 held openings
fixes 10,572 intervals on both sides. The choice of pulse rule
followed inspection of those records. The replay compares phase
answers with that separate full calculation. All 21,134 available
answers match. On 26 of them counting only local intakes would have
lost a return. On ten sides a signed path in the full books permits
an answer even though a forward pulse never reaches the requested
intake. The pulse reader abstains there.

This removes the need to inspect future contacts for the available
readings if an instrument can carry the phase locally. It still
takes a separate comparison to establish physical duration or the
response of a clock under a change of source.
