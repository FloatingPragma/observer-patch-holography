# A pair that meets elsewhere and returns

**Level-Indexed Repair v0.1.** On a bounded Level 202 patch,
observer 65180 reads three payers at credits 3, 15 and 27. In
between, observer 65173 reads three at 6 and 18. The first
observer can detect both intervening meetings from its own
clock reports. A single preparation supplies the two branches.
There are no later launches.

On the regular part of the opening the two changes split, meet,
split again and return together. We give a lower bound on the
length of such a cycle and a construction attaining it. A
stationary comparison counts four beats between successive
reports where both reports close. The same timing occurs without
the travelling pair. This leaves the conversion to proper time
open. The final law remains open.

[Which sign did the circuit carry?](REFERENCE.md) The same
opening admits a description with three missing pairs when
the reference can pay all three doors at once. We bound that
ambiguity for the same hands and aligned issue counts.

[How many ticks must a clock distinguish?](PATTERN.md) On
the bounded patch three neighbours force a minimum pattern
of twelve ticks for a single pair. The complete Level 5
panel excludes even this pattern on the retained books.

## 2a · What the three readers measure

Each receipt advances a reader's credit by one. A group of
receipts closes at the next local issue. A meeting reading
requires all three sides in that group. We use its last credit
as the date. A credit mark reports the greatest credit learned
from the other registered reader. The [service](../../../../SPEC.md)
carries marks through ordinary payments.

| Reader | Chart position | Whole Level 5 | Bounded 202 |
| --- | --- | ---: | ---: |
| Departure and return A | (0,0) | 2034 | 65180 |
| Other meeting B | (−2,0) | 1937 | 65173 |
| Stationary comparison C | (0,−3) | 1934 | 64158 |

These are register numbers at rotation zero. Register A with B,
then C with B on a matched replica. Each pair reads both ways
in its own run. The two registrations gave the same payment
books on the retained panel. The stationary comparison is
another circuit of payments on the same traffic. Its physical
rate has no independent calibration.

### One circuit and its controls

For the first phase with both branches and the stationary
comparison, the following are the actual credits within the
first 27 at each reader.

| Observation | A | B | C |
| --- | --- | --- | --- |
| Complete 5 | 3, 15 | 6, 18 | Every third from 3 |
| Bounded 202 | 3, 15, 27 | 6, 18 | Every third from 3 |

Moving the opening by one phase predicts that each circuit
date advances by three credits modulo twelve. C keeps the same
dates. Omitting either branch predicts no three-payer meeting
on the circuit. Omitting C's pair removes its three-payer beat.

Test four phases, each subset of the two branches and both
settings at C. Repeat the empty and complete branch settings
in a second orientation with reversed priority. Some openings
coincide. In particular the last phase starts both branches
at the same site. The counts measure agreement on this panel,
with no statistical independence assumption.

At each multiple of three through 27 test the joint forecast
at A, B and C. All three groups have a closing issue through
at least that credit.

| Test | Complete 5 | Bounded 202 |
| --- | ---: | ---: |
| Joint dates match | 404/432 | 432/432 |
| First meeting at A followed by another twelve credits later, full branch settings | 4/16 | 16/16 |
| Observed A to B to A returns, including further cycles | 4 | 20 |

The first joint miss on Level 5 is at credit 18. We retain
the later discrepancies. The [reader](circuit.py) verifies
each counted return by finding a payment path from A at c to
B at c+3 and from there to A at c+12. Paths use local order
and matched sender, receiver and directed ordinal. They certify
a causal comparison. They cannot assign identities to units
exchanged when branches meet.

### A second clock and a control for the result

On the C,B registration consider B's three-payer dates c while
C's pair is present. At C wait until the received mark reaches
c. Close this intake with an issue and read its last credit R.
On the single-circuit panel, R=c+6 in 12 of 12 closed cases on
Level 5 and 14 of 14 on bounded 202. Four further reports on 202
lacked a closing issue in the prefix. For successive meetings
twelve B credits apart with both reports closed, C counts **four**
three-payer groups between the two reports, excluding the first
endpoint and including the last. There are four such comparisons
on Level 5 and six on 202.

Keep the dates c and remove the circuit. The C mark known at B
on c and the closing date R both agree with the original
comparison wherever R was available. All eight stationary
payment books per level match their controls. Even the complete
retained sequences of B marks at C match in four of eight cases
on Level 5 and all eight on the patch. Timing by C therefore
does not by itself detect the pair.

## 2b · Detecting the other meeting from A

At A's own credit c, look at its latest B mark. Test whether
it has reached c. For one pair or less, this test identified
all B meetings among the nine specified dates per run, with
24 hits on Level 5 and 36 on bounded 202 and no false reports
in 432 comparisons on either level. B's own book supplies
the independent check. The decision uses only A's record.
The credit numbers share a prepared origin convention. There
is no assumption of simultaneous readings.

We chose this detector after examining those records. Before
running a further test we predicted its failure with overlapping
trains. Place zero to four pairs on the same circuit, one per
chosen phase. Let w be the four corresponding bits and index
cyclically from zero. At c=3k the ideal predictions are

    three payers at A      w[k−1]
    three payers at B      w[k−2]
    A has heard c from B   w[k−2] and not w[k−1]

The report picks out the transition from occupied to empty.
A second meeting right behind the first hides the first from
this detector.

| Train test, all 16 words with C off and on | Complete 5 | Bounded 202 |
| --- | ---: | ---: |
| Joint date forecasts correct | 200/288 | 288/288 |
| B readings with three payers | 96 | 144 |
| Of these, detected at A by credit c | 48 | 72 |
| Alarm agrees with transition in the measured A and B groups | 280/288 | 288/288 |

There were no false alarms. Rotation one with decreasing
priority was held for the train test. The complete Level 5
panel agrees through credit 15. All eight exceptions to the
transition test occur at 18. B has three payers at 18, A has
01 ending at 17 and a singleton ending at 18. Its mark has
yet to reach 18. The proof below uses a regular interior,
which this observation no longer matches.

### Why there is a blind interval

In the calculation below put t=4k−5. B receives a first
group of one or three at t, reaching c−2 or c. Two transfers
later it has reached c in either case. A has the same choice
one transfer later, at t+1 and t+3. Summing the actual
intake counts below gives these dates. The previous offsets
at the opening vanish at both readers.

The two sites are three contacts apart. A report of c can
therefore reach A by its credit c only if B reaches c early
and A reaches c late. In that case the issue lists give the
route

    B → (−1,1) → (0,1) → A

over exactly three contacts. The [finite check](circuit_bound.py)
traces the actual doors of the train for every word. When
both sites have three payers, A reaches c two transfers too
soon. This reading tests a report about a meeting. The report
travels back by a shorter route than the returning pair.

## 1 · A sharp bound for the return

Take a regular part of the three-door chart. Allow the ordinary
traffic to vary from site to site. At each site one visit pays
one or two doors in cyclic order and the next pays the remaining
doors. Incoming payments must sustain this repeat. There is one
retained unit and no reserve. Consider precisely two positive
changes in cumulative issues as in the [prefix calculation](TRANSFER.md).
We seek a periodic return to the same site and phase after a
joint visit at a different site. No spatial period or stripe
symmetry enters the lower bound.

A period is a multiple of four transfers since we require the
same traffic phase. A split cannot reach another joint site in
one transfer, and a meeting after two at a different site would
supply a four-cycle. There is none in the contact chart. Among
a cyclic list of meetings visiting at least two sites, two gaps
or more change site. One of these gaps is at most half the
period. Start there. A period of four is impossible. It remains
to test gap 3 or 4 for period 8, and gaps 3 through 6 for period 12.

Translate the start to A and number its ordinary paying door
zero. If necessary invert the two chart coordinates when
interchanging lanes. These operations preserve the cyclic door
order. At a positive double the ordinary mask must contain one
door. The first mask at A is thus 001 with door zero the low bit.

The [enumeration](circuit_bound.py) keeps all six nonconstant
masks at every unvisited site. A phase in the other half of the
period complements the bits. A single change takes the first
unpaid door following the paid ones. A double takes both unpaid
doors. For each possible next pair intersect the masks at every
visited site with those that give that step. Keep only positions
from which a return in the remaining number of contacts is
possible. Reject earlier returns of the same joint state at
the same phase since the evolution would already repeat.

One more necessary condition suffices. At an odd site the
number of first incoming doors must equal the size of its first
mask. At an even site it must equal three minus that size.
For each incoming bit ask whether it is forced or possible by
its sender's remaining masks. These two sums bound the allowed
incoming count. Reject only if every remaining mask is outside
the bounds. Dropping correlations enlarges the search. Even
this relaxation leaves no shorter route.

| Period | Steps to the other site | Partial paths checked | Completed |
| ---: | --- | --- | ---: |
| 8 | 3, 4 | 27, 79 | 0 |
| 12 | 3, 4, 5, 6 | 472, 369, 817, 2620 | 0 |

That restriction on ordinary visits matters. With zero or
three payments allowed, there is a shorter example. In the
table below each entry gives the first door and payment count
for phase 0 or 1. Take x and y modulo six for the row and
column. Dots mark unused positions. On the other visit,
advance by that count modulo three and pay the remaining
doors.

    01 12 .. 12 22 ..
    02 .. 22 20 .. 00
    .. 22 21 .. 02 02
    12 02 .. 11 12 ..
    11 .. 11 11 .. 00
    .. 13 22 .. 02 01

At all 24 positions, counting the incoming payments gives
the stated ordinary counts. Launch two changes from (0,0)
at phase zero and follow the first unpaid doors. Both reach
(2,2) after nine transfers and both return after twelve.
This is a calculation on a different repeating chart. The
[tests](../../../../test_paired_clock.py) check its balance
and return.

### Attainment

The [opening](circuit_run.py) repeats a tile with both chart
coordinates taken modulo twelve. At x+y equal to 0 or 1 modulo
three, read the corresponding three-bit mask in lexicographic
order. The masks describe phases 0 and 1. Complement them for
phases 2 and 3. A constraint search found the tile. The replay
uses no solver.

From A at calculation step zero, a positive double meets at B
at step 3 and back at A at 16, with no other joint visit in
between. The stationary pair meets at C every four transfers.
The four translates in phase have disjoint support at each
step, including when C is present. The checker verifies all
ordinary incoming counts on the tile, the issue bounds and
the repeated changes. Equality across the join gives the next
period by induction as long as the traffic persists.

To reproduce the opening let p be the cumulative change.
Use the four pairs of starting sites in `SEEDS` at t=−4,
select the branches and optionally put a double at C.
Advance each change through the first unpaid door, using the
next one too for a double. The first actual service is t=−2.
Advance the ordinary even and odd hands by their changes at
−4 and −3. At an even site with ordinary issue count n put

    1 + n + p(−2) − p(−4)

units and at each odd site leave one. The total is unchanged.
Every later visit issues n+p(t)−p(t−2) payments. Summing this
difference over visits telescopes. One lap contains four full
ordinary repeats, each supplying three receipts at A. The
positive double at the two ends gives the same offset, leaving
twelve receipts between the meetings. This proves an interval
in a local book within the construction. Calibration as proper
time and a comparison with a material clock remain open.

## Replay

Python 3.10 or later with assertions enabled suffices for the
first two commands. Regeneration uses NumPy and a C11 compiler
on Linux.

```sh
python circuit_bound.py
python circuit.py
python circuit_run.py
python circuit_run.py --train
```

The chart is centred at home 1017 on Level 5 and 32590 on
bounded 202. It uses radius 15 on the complete sphere and
radii 54 and 58 on the patch with actual collectors retained.
For each registration preserve the first 38 half-services
within seven contacts. Complete settlement verifies every
saved prefix. Reverse the traversal on the repeat and compare
all retained books and marks. The two bounded runs check
agreement inside this panel. Neither is a full 202 settlement.
The archive records the design, payment words in sorted chart
order, both registrations with fingerprints and marks, and
the repeat fingerprints.

SHA-256 of the decompressed bytes

- [Single circuit](circuit.json.gz) `95faa3fe405b3a31144d85f61307d92c269f0cc7fb4ac2db9e2b76182f70c063`
- [Trains](circuit_train.json.gz) `a12b0fa64723095cd07c83d47348021f94b432818ac389cc4839e2343a351e38`

The panel fixes the preparation, domain and resolution. A failed
return, a mismatched report or an earlier valid two-site cycle
on the stated class would refute the corresponding claim.
These observations do not identify a particle or its mass.
