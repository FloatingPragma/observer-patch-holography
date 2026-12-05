# Where does the charge arrive when the double undergoes a fresh repair?

Stations **1597173358 and 1597173359** book a fresh native primary service
on their mutual seam at material exposure $1/8$. They read their work collar.
The six ring stations keep exchanging stocks until exposure $1/4$. They
then separately report the original stock, the converted lower single and
the location of the charge $-e$. All six electric pointers remain with
the material. The guard stays parked during both halves. This is one
additional service on a blank work seam of a prepared replica.
[Source, named stations, original release and bookings](AFTER_CONTACT.md)

Use the same two releases from station 4 (1597173346) and station 5
(1597173358), with either an upper single or a transferred vacancy at the
mouth, station 0 (1597173359). At each launch try stock 5 and stock 6.
The independent adjacency calibration gives $\kappa=8$ to within
$0.000006$. With a blank ring both tags survive. With a vacancy, stock 5
still survives. Only the double, stock 6, can present the strict pair
$(6,0)$ or $(0,6)$ to the fresh service.

| Landing at exposure 1/4, full vacancy transfer and stock 6 | Launch 4 | Launch 5 |
|---|---:|---:|
| Strict collar and conversion to two singles | 0.00280450 | 0.99436640 |
| Original double at station 5, serviced | 0.00285095 | 0.00276620 |
| Original double at station 5, parked | 0.00362769 | 0.98089020 |
| Conserved charge at station 5, serviced | 0.00424773 | 0.49801106 |
| Conserved charge at station 0, serviced | 0.00139994 | 0.49526149 |

The strict service writes two upper/lower alternatives with opposite
amplitude signs. One unit of negative charge survives on the lower single.
The collar records orientation and coin. On separate replicas the endpoints
can measure either the electric increment or the real exchange on
their two stocks and facing pointer. The exchange gives $-1$ on every strict
write and zero on every quiet write. Resolving the two weak alternatives
by their electric increment on the strict copy removes that exchange
coherence. The continuing flights retain it. From launch 5 the unconditional
product exchange is $-0.99436640$ at the service and $-0.99048973$ at
landing. The six charge bins include both surviving and converted carriers.
An original-stock position measurement has seven outcomes, including the
converted branch. [All joint readings and controls](live-repair.json)

The calculation carries the calibrated ordinary hopping, its adjacency cost
and the native charged write through both halves. On a changed law with zero
load cost and the same gates, repair and geometry, the conversion probabilities
are 0.00387332 and 0.99222300. On the released law the adjacency forecast
from the earlier gain calibration has a worst-case reading error below
$0.000006$ on either flight. Each degree-40 propagation has a norm remainder
$\epsilon\le(t\lVert H\rVert)^{41}/41!$. The intervening repair preserves
norm, so the two-stage norm error is at most $2\epsilon+\epsilon^2$.
A separate sparse calculation keeps six explicit electric pointers and
recovers every held position and the exchange quadratures at both stations.
This tests local material conversion and subsequent charge arrival on
the booked circuit. [Executable experiment](live_repair.py) · [Independent cover calculation](test_live_repair.py)

```sh
python -B -O -m model.candidate_laws.reciprocal_seam.openwave.row_26.material_equivalence.live_repair
```
