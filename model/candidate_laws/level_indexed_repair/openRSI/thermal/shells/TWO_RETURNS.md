# How steady can two returns be?

**2a and 2b · OW-26 and OW-27 · opening 1486.** On the
[seven purchases](SEVEN.md), two returns between 19 and 3 require
more than **1.3569%** variation in at least one directional delay
under the proposed clock conversion. A third return with the stations
interchanged raises this to **2.7138%** on rows 1 and 6. Both tests
use completed intakes. Neither needs to time an issue or separate two
receipts within the same intake.

## The six dates and the longer control

Number receipts from first clearance in lap one, command zero, testing
each priority separately. From each indicated date follow the first
subsequent payment to 8 and then 8's first onward payment to the other
station. Match each directed payment by ordinal. At 3 use the **end**
of the receiving intake. Repeat the procedure for the return.

| Purchases | Launch | Turn | Return |
|---|---|---|---|
| All seven | 19[2, 5] | 3[6, 12] | 19[4, 7] |
| Rows 1 and 6 | 3[2, 8, 14] | 19[2, 5, 8] | 3[6, 12, 18] |

The [reader](two_returns.py) checks the paths in the [eight books](seven.json.gz).
On each leg from 19, 8's matched issue carries the specified new mark
of 19. The payment arrives at 3 on signed posting 14, 29 or 44 at
ordinary priority, one later at reversed priority. The
[committed readings](news.json.gz) at postings 15, 30 and 45 first
show these advances, with absolute marks 123, 126 and 129.
The legs out of 3 use payment order. They indicate causal paths,
without identifying a tagged reply or a freely travelling ray.

Require identical local intervals for identical signed prefixes, including
the received marks at 19 and both known components at 3 after each
intake. The prefixes agree through the last selected date at each
station within each table row. Row 6 matters because its early marks
at 3 still agree with row 1 when other purchases of its size differ.
Different preparations of a separate clock could defeat this assumption.

Assume the [stationary three-clock comparison](TRANSFER_PLAN.md) holds
throughout each block. The 104-lap mean at 19 is 198. The corresponding
required squared duration weights at 3 range from $2013/4$ to $517$.
Thus the largest relative conversion divided by the smallest is
$q=\sqrt{188/183}$. Only this contrast enters. Origins are free.

## A sharp comparison on the selected dates

As in [the longer exchanges](EXCHANGES.md), take the largest divided
by the smallest total delay **within each direction and trial**. Call
the maximum of those ratios C. Include all handling. Let $a_i,b_i$
be launch and return dates at the starting station, and $s_i$ the turn
date on the other clock. Require positive delays and $b_i<a_{i+1}$.
Use the two extreme rates, scaling the turn clock so they are 1 and q.
Translations of the two clocks absorb both offsets since the rates differ.
For rate g the delays are $g s_i-a_i$ and $b_i-g s_i$.

Reverse the rounds, negate dates and swap launches with returns.
Average this schedule with the original. The ratio bounds persist
because each is a linear inequality between positive delays. The last
turn is now at s and the first at $-s$. The two directions have
equal minima at each rate. Call them l at 1 and h at q. Subtracting
the last forward delays and then the last reverse delays gives

$$
 (q-1)s\le\min(Ch-l,Cl-h).
$$

With two rounds $2s>2l$ by strict separation at the lower rate.
With three, the middle turn is at zero. Its return at the higher
rate is at least h. The next launch is later, so $s>h+l$.
The right side is at most $(C-1)\min(l,h)$. Hence **$C>q$** for two
and **$C>2q-1$** for three.

For sharpness take turns $(-1,1)$ or $(-2,0,2)$. At each turn t
set the launch to $\min(t,qt)-1+\epsilon$ and return to
$\max(t,qt)+1-\epsilon$. For small positive $\epsilon$ all orders
are strict. At both extreme rates the delay range runs from
$1-\epsilon$ to the claimed infimum minus $\epsilon$. Intermediate
rates stay inside it. This proves sharpness for each selected list
alone, leaving all other appointments unconstrained.

Run `python3 -IBS two_returns.py`. The archives establish the pairing
and local agreement. Neither the conversion nor the elapsed delays
are measured. Variable handling can supply the entire variation.
