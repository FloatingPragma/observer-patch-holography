# One observer reads a reversal between two paid tickets

**2a · Local reading.** After the eleven-plus-ten probe begins, observer
434 waits for its second receipt from 381. It reads its very next two
journal entries without skipping payments. On opening 1501, placement
10, it first hears from 371 and then pays 381. Moving one source grant
from home 0 to 3 reverses their order on placement 11. Both are positive
entries in 434's own book. It can establish the order with no clock
comparison between homes. [Native preparation and probe archives](../../../../cut_variance/entropy_volume/material_probe/README.md)

| Home 434's entry | Placement 10 | Placement 11 |
|---:|---|---|
| 4132 | Receives from 381 at credit 2065 | Same receipt at 2065 |
| 4133 | Receives from 371 at 2066 | Pays 381 at 2065 |
| 4134 | Pays 381 at 2066 | Receives from 371 at 2066 |
| 4135 | Pays 371 at 2066 | Same payment at 2066 |

The starting credit is 2059 on both placements. The anchor (381,0,683)
is the eleventh local action and sixth receipt of the probe. The two
reversed tickets are (371,2,688) and (434,2,690). The following payment
is (434,0,690). Each ticket identifies its issuer, outgoing door and
ordinal. Different journal entries can carry the same credit because a
payment leaves the issuer's credit count unchanged.

**2b · Shared order.** At pulse ranks 8–9 all 596 tickets and both
bounding pulse dates match between placements 10 and 11. Comparing every
in-cut entry at all 226 participating homes, including its ticket,
action, peer, payload, entry and credit, singles out home 434. It has
six in-cut entries on each placement. On control placements 2 and 3
all 227 participating homes match across all 599 tickets. Establishing
the change of 251 directed precedence relations across the 596 tickets
requires pooling books. A single home can establish the local reversal
directly. [Complete regional comparison](../README.md)

| Opening | Source placements | Next two actions after the second receipt from 381 |
|---|---|---|
| 1501 | 10 | Receives from 371, pays 381 |
| 1501 | 2, 3, 7, 11, 14, 15 | Pays 381, receives from 371 |
| 1501 | 6 | Pays 503, pays 381 |
| 1500 | All eight | Pays 503, receives from 503 |

All eight 1501 pulse intervals include both absolute target tickets.
On opening 1500 only the payment appears in 434's full probe journal,
and neither ticket falls in the chosen interval. The second receipt
from 381 still exists and selects the two actions shown. Opening 1501
was held for the previous source detector. The comparison at 434 was
discovered by inspecting that opening. This table tests the reader's
domain on archived preparations.

## Which entropy belongs in a gravity equation?

On opening 1501, source homes can first compare their clearing books
and answer “was this placement 11?” Later, 434 can answer “did I receive
from 371 and then pay 381 immediately after the anchor?” Under the
original parity exposure (1+tχ)/8 the first answer is yes with chance
(1+t)/8 and the second with (1−t)/8. They never both say yes. The
probability that both say no is 3/4. The entire distribution of pulse
member sets stays fixed along this variation. [Exposure and spatial-volume premise](../README.md)

Let h denote binary Shannon entropy in nats. At t=0 the entropy of
the first reading has slope +ln(7)/8, the second −ln(7)/8. Pooling
their answers gives three outcomes with entropy
**h(1/4) + h((1+t)/2)/4**, whose slope there is zero. If this is an
admissible path at fixed proper spatial volume with one area response,
one normalization and identical other terms, a stationarity equation
dS + λ d⟨A⟩ = 0 cannot use all three record entropies interchangeably.
It must identify which observer algebra, entropy and region supply its
premise. These records settle the three entropy responses on this
preparation. The physical area, fixed proper volume, and identification
of a regional matter entropy remain open.

Run `python3 -I -S -B check.py` here with Python 3.10 or later.
[Readback](check.py) · [Dated observations and joint counts](readings.json)
