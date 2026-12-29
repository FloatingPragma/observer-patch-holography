# A paid loop separates the two arrivals

Observers 65180 and 64128 can read the pair
[together](MOVING.md) or as two singles. The choice
depends on three actual payments around each of two
faces. Reverse the first loop and the two arrivals
are three receipts apart at both readers. Reverse only
the second and the first reader still sees them together.
Neither change affects the isolated launches at the
return readers.

These are results of [level-indexed repair v0.1](../../../SPEC.md).
The final law remains open. [Plan](RINGS_PLAN.md) ·
[Reader](rings.py) · [Native runs](rings_run.py) ·
[Records](rings.json.gz) · [What the later pages tell us](PAGES.md)

## 2a · Calibrating the circulation

Use the [six sites of each loop](RINGS_PLAN.md)
in the listed order. At sites 2, 4 and 6 take the first
run of issues closed by a receipt. Count one for a
payment to the next site and subtract one for a payment
to the preceding site. The three senders together read
**−3 or +3**. Each of the three recipients confirms which
contact paid it on its first closed intake. The three
issue lists change from 20, 12, 1 to 12, 01, 2. Other
issues outside the loop are unchanged on this first visit.

The preparation changes three initial directions and
no stocks. The reading measures the orientation of the
**first odd dispatch**. It is not a sustained current.
On the blank, every count on every visit is unchanged.
The three other sites still receive once each from
the loop and each outside contact keeps its payment.
On the next odd visit the remaining doors give the
complement, so ordinary traffic repeats.

## 2b · Predicting both readings from the launch and the loops

Read the launch at (−3,0) and (−4,1) and the two loop
reports. The [plan](RINGS_PLAN.md) gives the preparations.
The first closed payer groups identify the six launches.

| Launch | At (−3,0) | At (−4,1) |
| --- | --- | --- |
| Blank | 12 | 1 |
| Left | 1 | 1 |
| Right | 2 | 1 |
| Both | 0 | 1 |
| Late | 12 | 2 |
| Staggered | 1 | 2 |

For both together the following table predicts the
two downstream readings in order.

| First loop | Second loop | At 65180 | At 64128 |
| --- | --- | --- | --- |
| −3 | −3 | Together | Together |
| −3 | +3 | Together | Separated |
| +3 | −3 | Separated | Separated |
| +3 | +3 | Separated | Separated |

All other rows are independent of both choices. Use
group four at 65180, eight at 64128, and the next two
groups when needed. The Level 5 counterpart 2034 has
the first reading only. Addresses use rotation zero.

| Reading | Groups |
| --- | --- |
| Blank | 0, 12, 0 |
| Single from left or right | 01, 2, 0 |
| Together | 012 |
| Late single | 0, 12, 01 |
| Separated or staggered | 01, 2, 01 |

For the last row match the two payments through side 1.
They are tickets three and four at the first return,
five and six at the next. At each end its own receipt
count advances by three between them. The sender
issues at credits 7 and 10, or 13 and 16. The receiver
records both at those same numbers or both one earlier,
57 comparisons each across the two returns. Reading
the difference of the two stations' numbers as a flight
time would depend on receipt order.

The 288 openings gave 24 joint readings and 72 separated
readings at the first return. Of the 144 continuing to
the second, six gave a joint reading and 42 separated
readings. These counts include the staggered control
among the separated readings. All results agreed with
the predictions. The route calculation also gives every
entry in 32,976 retained book prefixes, including the
shorter and longer readings of the same stations.

**Ambiguity.** With the first loop at +3, compare both
together against the staggered preparation. The launch
books differ. The 1,260 matched pairs of retained books
at first coordinate zero or higher agree exactly. Even
the ordered payments there cannot distinguish these two
histories. [A third source mark](PAGES.md) can make a
different earlier reading available to both observers.

## 1 · Why the first reversal matters

Use the [signed advances](LIFT.md) of the cyclic payment
rule. Start at the current joint departure with local
coordinates (0,0). One advance always takes the ordinary
next available door. The second takes its successor when
they meet. The table gives the two positions, without
attaching an individual identity to a branch.

| Transfer | First route | Second on −3 | Second on +3 |
| ---: | --- | --- | --- |
| 0 | (0,0) | (0,0) | (0,0) |
| 1 | (0,1) | (−1,−1) | (−1,−1) |
| 2 | (1,2) | (−1,−2) | (−1,−2) |
| 3 | (2,2) | (0,−2) | (0,−2) |
| 4 | (2,1) | (0,−3) | (1,−1) |
| 5 | (1,0) | (0,−2) | (1,0) |
| 6 | (2,1) | (1,−1) | (0,0) |
| 7 | (3,1) | (2,−1) | (1,0) |
| 8 | (3,0) | (3,0) | (1,−1) |
| 9 | (3,1) | (2,−1) | (1,0) |

The reversed door at (0,−2) changes transfer four.
On −3 the original departure recurs translated
by (3,0) after eight transfers. On +3, from transfer
nine the second route follows the first four transfers
behind. Compare each of the eight positions of the
first route with the one four behind. They are distinct
and all have second coordinate at least zero. No later
loop can affect either route, since every changed door
has negative second coordinate. The eight positions
repeat in translation. This proves the rule for an
arbitrary sequence of loop choices while the regular
traffic lasts. The staggered launch starts the two
routes already four transfers apart.

The experiment tests a controlled separation of the
joint pattern. It supplies no calibration of an electric
field, physical deflection, proper time or rest energy.

## Replay

Run `python rings.py` here and `python rings_run.py`
in the native environment. The [two panels](RINGS_PLAN.md)
are read on the same settlements. Both work orders agree
on the entire Level 5 fingerprint. The two Level 202
windows give identical retained books. The uncompressed
records have SHA-256
`de7ccfe383a9497e74c3970cb05aefd558ee4df495797224db05d0443f90acba`.
