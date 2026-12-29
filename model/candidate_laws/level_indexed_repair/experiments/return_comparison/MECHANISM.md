# Why the six stations repeat

Use the [reference payment rule](../../SPEC.md) on the coloured
part of the [opening](PLAN.md). Count the first alternating
emission as n = 0 for this calculation. Rotate the names of the
colours so that the opening phase is zero. These indices are for
the proof. The detectors count entries in their own books.

## Two payments at every visit

At emission n each ordinary payer faces colour n modulo three and
has three units. It pays n and n+1 and keeps one. Each receiver
gets exactly two payments because the three incident colours are
distinct and shared across their edges. The next visit to that payer
is two emissions later and its hand has advanced two places.
The initial stocks three and one on the two lanes start this induction.
In a finite region apply the induction only as far as all required
inputs are ordinary. The first loss of a required contact at the
boundary can spread by at most one edge per emission. The period
observed farther into the records is a separate finite measurement.

## The two cycles

Call the edge from j to j+1 the next ring edge. Site numbers wrap
modulo six. Its colour is j+2. The preceding edge has colour j+1
and the exterior contact has colour j. In the following comparison
all differences refer to payment counts on directed edges.

* In the forward opening the first extra payment goes from 0 to 1.
  At emission one, 1 can pay three neighbours and 5 pays only its
  exterior neighbour. The missing payment is from 5 to 0.
* In the backward opening the first missing payment is from 2 to 3.
  At emission one, 3 can pay only its preceding neighbour and 1
  can pay all three. The extra payment is from 1 to 2.

Thus at n = 1 both openings add a payment from n to n+1.
Forward omits the payment from n−2 to n−1. Backward omits the
one from n+2 to n+3. This continues at every further emission
in the ordinary region. To check the induction, increase the next
receiver's budget by one and decrease the omitted receiver's by
one. Both can still keep one resident after paying. A three-payment
burst advances the hand one place more than usual. The single
payment on the next visit restores the ordinary phase. The reverse
sequence first loses one place and then restores it. More explicitly,
the changes of a station's **outgoing colours** are as follows.

| Opening | n−j modulo six | Actual colours in order | Change |
| --- | ---: | --- | --- |
| Forward | 0 | j, j+1, j+2 | Add j+2 |
| Forward | 2 | j | Remove j+2 |
| Backward | 4 | j+1 | Remove j+2 |
| Backward | 0 | j+2, j, j+1 | Add j+2 |

All other issues retain the ordinary order. For the very first
emission only, omit the forward removal and the backward addition.
Those are the two failed starting windows in the original forecast.
At each site only the timing of the payment to its next ring
neighbour changes. The exterior contact stays ordinary in both
directions. Every site issues six times per cycle, receives six
times and hears from its exterior neighbour twice. The sign names
refer to the order of the three bursts. Both differences travel
round the ring in the same spatial direction.

## A check by a receiver three contacts away

For source 3 the path runs 3 to 4 to 5 to P5. For source 4 it
runs 4 to 5 to 0 to P0. Here Pj is j's outside neighbour.
At emission j the first link is omitted in the ordinary opening
and paid on both cycles. The following two payments along the
path are available on the two cycles at j+1 and j+2.
The two sources have reached credits 5 and 4 respectively on
the forward and backward openings when each sends. The ordinary
record instead forwards an earlier credit of 2. A later source
date cannot travel three contacts by this comparison. On each
path the [reader](read.py) follows the actual bilateral tickets
in reverse and checks that the specified source date reached
the receiver. The native peer field independently checks for a
later date arriving by any path.

## Why this leaves no extra inventory at clearance

For this calculation a legal payment uses a surplus and turns the
hand. A legal order determines the same final directional totals
as ordinary service. Indeed, compare a legal sequence with a settled
one on the same opening. At the first issue that would exceed the
settled issue count at its station, that station has already used
its entire settled sequence of doors. Its incoming payments cannot
exceed the settled ones, since every neighbour has used a prefix of
its own sequence. Its stock is therefore at most one, a contradiction.
Apply the bound both ways. This argument concerns totals. Histories
and clock reports can depend on the order.

In the backward preparation site 1 has two units. Paying its first
door to 2 restores the original holdings and hands. Forward needs
one preliminary step because 5 starts with only one unit on the
blank. In both openings let 4 make its first payment, to 5. On the
blank, 5 can now pay 0. This leaves both openings with identical
holdings and hands. Consequently the blank owes exactly one more
payment from 5 to 0 over its full history. The same reductions work
together and remain legal with any common nonnegative extra opening
funding. They preserve the collector totals. They are comparisons
of legal orders, never a recipe for simulating the signals.

The [anchored work standard](../particle_identification/energy/rest_pair/README.md)
prices equal future working capacity and pools the collector. No
extra grant remains recoverable on this comparison. A measurement
that prices an earlier deadline, a specific transient directed task
or a clock history would pose a different question.
