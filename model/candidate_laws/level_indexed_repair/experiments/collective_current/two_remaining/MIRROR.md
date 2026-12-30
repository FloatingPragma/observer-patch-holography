# Two payments leave a trace in the missing payments of another panel

At home 32588 on the Level 202 chart, two separate releases leave
the direction of a later payment unknown. **Three different
destinations fit both books.** One extra reading resolves it.
Ask busy register 64141 which side it paid first on the first
release. Side zero predicts that the pair sends a payment from
32588 to 32577. Sides two and one predict 32582 and 32591.
All three answers occurred on the corresponding preparations.

The calibration uses a reflected set of local instruments. The
example is seed 86034 and its two changes of direction. It tests
[level-indexed repair v0.1](../../../RULE.md). The final law remains
open. [Plan](MIRROR_PLAN.md) · [Reader](mirror.py) ·
[Acquisition](mirror_run.py) · [First group](mirror.json.gz) ·
[Direction changes and fresh tests](mirror_turns.json.gz)

## 1 · How the two readings fit together

At every home in a prepared region, use one register for sparse
traffic. Use the other register at the reflected home for busy
traffic. The reflection fixes the centre and its first side.
At each home it reverses the order of the three sides. A contact
changes lane. Give the sparse register the parity of the home's
contact distance from the centre. This keeps the two groups
separate inside the region. The [reader](mirror.py) checks this
assignment and every reflected contact used in the test.

Each station has one parked unit. At launch the sparse centre can
pay twice. The busy centre can pay once. Other busy senders of
that parity can pay three times. Everyone else starts with the
parked unit alone. In the two single runs start one contact
further along, at one of the two receiving homes. Give that
sparse station one payment and its busy partner two. The busy
background moves to that parity. Both singles use the centre's
direction after the two payments of the original launch.

Let the next sparse door be $d$ and the local reflection be
$F(j)=a-j$ modulo three. Set the busy door to $F(d-1)$.
A sparse payment count $k$ takes the first $k$ doors starting
at $d$. The busy count $3-k$ takes the images of the other
doors, starting at $F(d-1)$ and advancing in native order.
The next busy door is

$$
F(d-1)+3-k = F(d+k-1) \pmod 3.
$$

This proves the same relation for the next pair of hands.
Every issued payment is missing on the reflected side and
conversely. Both stations empty their spendable stock at each
dispatch. The next counts come entirely from the incoming
contacts. Induction therefore gives the complement on every
directed contact, including when both branches meet or a
station receives nothing. This concerns payment sets. The
packets, their order and the journal lengths can differ.

## 2a · What the busy readers can forecast

With at most two sparse units, a busy station receives at least
one payment at every receiving opportunity after launch. Each
nonempty intake funds an issue before the next intake. Thus a
reader counts consecutive blocks of receipts, even when their
width changes. The absent payers in each block identify the
reflected sparse transfers. Compare the books after settlement.
The test supplies the start, the reflection and the relation
between the hands. It assumes no direct mail between panels.

| Preparation | Pairs | Correct sparse transfers including both singles | Pair advances changed by shifting one busy door |
| --- | ---: | ---: | ---: |
| Complete Level 5 | 12 | 312 of 312 | 84 of 84 |
| Level 202 windows | 24 | 1,104 of 1,104 | 283 of 288 |

Shifting the busy centre by one place changes the reading at
launch in every trial. The actual sparse pair remains the same.
These counts compare records within a run. The separate tests
below use one preparation to predict a different one.

## 2b · When do two singles predict the pair?

For a first estimate, add the two single routes after launch.
In 11 trials they meet and the next two departures differ from
that estimate. In ten other trials a branch uses a door whose
setting the other branch has changed on an earlier occasion.
The first disagreement occurs with the branches apart. In the
other 15 trials the estimate holds through the window. No pair
has two further meetings after launch inside these windows.

A second reader takes the first direction each sender used in
either single. Advance that direction once for **each** earlier
departure there in the joint forecast, counting both arms.
Until the first disagreement, every sender required this way
appears in at least one single, since both routes agree with
their separate histories up to that departure. The reader
predicts the place and both destinations at the first
disagreement in all 21 cases.

After the split this rule predicts 286 of 336 advances with
no errors, including 35 advances after a first disagreement.
It covers 20 runs to the end. On the other 16, it encounters
a site neither single used as a sender. Rotating that site's
opening direction in both panels leaves both sparse single
books identical through the window. In each case all three
settings agree through the preceding pair advance and give
three distinct answers on the next one.

The first issue of the corresponding busy register reveals
the unmeasured direction by the formula above. Asking for
such an issue only when needed takes 45 extra readings in the
16 original runs and completes them all. The same procedure
predicts both alternatives in each case.

### Withhold the pair altogether

Use six fresh Level 5 openings and twelve Level 202 openings.
Every busy station in the panel pays during one of the first
two dispatches, one for each lane. Take the first paid side
at each station from
one single. Invert the reflection and back up the centre
two places. This also recovers the launch directions.

The first single predicts **372 of 372** paired transfers,
including 300 after the first two advances. The second single
alone gives the same forecast. The busy panel in the paired
run also suffices without the singles, using the original
centre setting. These three predictions concern the same
372 transfers. They are separate ways to check one inference.

### How many gaps can a local clock tolerate?

In two controls all three sparse neighbours point back to the
centre. With two releases the busy centre counts one receipt
then two. At the second return the sparse pair uses one
neighbour that paid home before and one fresh neighbour that
can pay home for the first time. With three releases all three
sparse neighbours pay home together. The busy centre gets
nothing on that return. Its first visible group of three comes
on the second return. Two other registers each count two groups
of three across those same opportunities.

| Level | Busy centre | Outside registers | Centre groups with two | Centre groups with three |
| --- | ---: | --- | --- | --- |
| 5 | 2035 | 2021, 1943 | 1 2 3 | 3 3 |
| 202 | 65181 | 64131, 65175 | 1 2 3 3 3 3 | 3 3 2 3 3 |

The outside registers are on the second side after the forced
return on each of the first two sparse spokes, reflected into
the busy panel. The page comparison uses the common preparation.
A count of intake groups tracks the available occasions for
up to two gaps here. Three gaps can hide one. The repeated
duration of those occasions requires independent calibration.

### Where does the result transfer?

The working radii are 15 and 25. The two panels start on
opposite lanes, one service apart. Retain seven and twelve
transfers respectively from launch. A reading at distance at
most $T$ in the first $T+1$ services depends on opening data
at most $2T+1$ contacts away. The code checks that the two
balls fit within a single depth-five or depth-eight subdivision,
with identical interior doors and no collectors or protected
homes through Level 202. Thus the same local preparation and
orientation give these same readings on every level from 5
or 8 respectively through 202. The proof concerns the retained
windows. A larger or later structure could distinguish levels.

The first runs settle the complete Level 5 sphere in both work
orders. The Level 202 runs settle physical regions out to 28
and 32 contacts, reversing the work order on the larger one.
Both regions reproduce every retained byte. The boundaries
absorb. No complete Level 202 simulation is claimed.

These results explain a failure of addition through shared
door memory. A particle interpretation needs a persistent
identity and independent responses that distinguish it from
this mechanism. Binding, electrical charge, spin, proper time
and rest energy remain open.

Run `python -IBS mirror.py` here to check the stored readings.
With NumPy and a C11 compiler, `python -IB mirror_run.py`
repeats all settlements and checks the uncompressed records.
