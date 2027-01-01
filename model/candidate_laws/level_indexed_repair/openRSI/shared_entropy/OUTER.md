# Observer 25 can time a return that looks the same at 2

**2a and 2b · OW-27 calibration · Level 2 · one deposit.**
When a payment from 2 returns by a route of seven or nine interior
issues, 2 records the same six entries from funding to repayment.
Observer 25 can distinguish the routes by counting **four or five
of its own issues**. After a count of five, two senders give
a test of stationary delivery. No price per operation is needed.

Use the [single release](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_cycle/order_entropy/region/recurrent/clocked_sky/boundary_capacity/area_reading/survey_geometry/modular_cost/ENTRIES.md)
of [level-indexed repair v0.1](../../SPEC.md). The full arm has
one resident at each of 12, 25, 2, 7, 0, 33, 65 and 38. Put 10,800
extra units at 12 alone. Use both intake orders at seeds 1477, 1901
and 2026. Match payments by direction and ordinal.
[Original books](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_cycle/order_entropy/region/recurrent/clocked_sky/boundary_capacity/area_reading/survey_geometry/modular_cost/entries.json.gz) ·
[Check](outer.py) · [Finite supply controls](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_cycle/order_entropy/region/recurrent/clocked_sky/boundary_capacity/area_reading/survey_geometry/modular_cost/last.json.gz)

## A local clock at 25

Between consecutive receipts from 2, start at the first payment
from 25 to 2. Count 25's issues **strictly between** that start
and the ending receipt. Call the count $w$. The start funds a
launch from 2 to 7. Trace its interior path until it returns to 2
or reaches collector 640. Count the interior issues including the
one that exits. During sustained supply the result is as follows.

| Path after launch | $w$ | Occurrences per 141 recurrent launches |
|---|---:|---:|
| Returns in 1, 3 or 5 issues | 3 | 50 |
| Returns in 7 | 4 | 4 |
| Returns in 9 | 5 | 1 |
| Goes to 640 | 6 | 86 |

In the two middle rows the book at 2 reads **hear 25, pay 7, hear
25, pay 640, hear 7, pay 25**. Between the same two markers at 25 the
number of receipts from 12 is $w$ on ordinary priority and $w+1$
on reverse. The extra issue on the longer trip goes with one more
receipt from 12 either way. Both priorities give the same $w$.
The clock measures the whole interval to repayment, including the
work at 2 and both transfers between 25 and 2.

**Why these counts follow.** For the proof only number the visits
at 25 starting at zero for the funding issue. The next visit of 2
launches the payment. While 12 pays once per visit and no repayment
has yet arrived, 25 makes one issue per visit in the order 12, 640,
2, repeated. Thus the first payment from 25 reaches
2 on its visit 3 after launch. If no reply comes from 7, another
reaches 2 on visit 6. The single-trip bound in ENTRIES
gives a reply from a path of length $m$ on visit $(m+1)/2$.
After launching, 2 needs two receipts to pay 640 and then 25.
With a reply the second is at $\max(3,(m+1)/2)$, including the
case of two receipts together. Without a reply the second is at
6. Observer 25 hears the repayment before issuing again.

There is one change of phase. In the visit that books the repayment
25 has two units to issue. After $w=3,4,6$ the next funding payment
to 2 is the last issue of its visit. After $w=5$ it is the first
of two, immediately followed by a payment to 12. The next launch
goes straight from 7 to 640 by the cyclic door order. Observer 2
then hears from 25 on visits 2 and 5. Including that immediate
payment to 12 gives six issues again and restores the usual phase.
On each full arm the first funding issue ends its visit. Visits
are used to derive the counts, never as elapsed time.

The first 400 windows fit within the initial supply. The first
funding issue needs at most eight payments from 12. The recurrence
above puts subsequent funding issues at most eight payments apart.
Initially 12 can pay 25 at least 3,600 times. The
[replay](outer.py) also checks every completed window against its
own traced path, including those later in the bank. It finds 3,620
windows over six banks. On the recurrent cycle **41 previous counts**
at 25 determine the next count and hence whether 7 replies. All
141 such words differ. The lists 21011 and 21221 in ENTRIES have
the same previous 40 counts but give 4 and 6. This minimum uses
only the sequence of counts. Allow eight launches for the transient.
All 3,326 forecasts starting at launch 50 agree.

## A change of containment between two senders

On the recurrent cycle every 5 is followed by 6, 6. On 25's book
mark the three ending
receipts from 2 as $B,D,F$. Let $P$ be the last receipt from 12
before $B$. Count seven more receipts from 12 to $Q$, then seven
more to $R$. All **24** occurrences give

$$ P < B < D < Q < R < F. $$

Indeed the advanced launch after the 5 brings the next repayment
on the sixth visit of 25 after $B$. The ordinary phase then
brings the next one on the eighth visit after $D$. There is one
payment from 12 per visit. The priority between 2 and 12 at 25
stays fixed. Thus there are six payments from 12 strictly between
$B$ and $D$, and eight between $D$ and $F$, either way.

For example, the first at seed 1477 starts with launch 41. The entries
in this order are 641, 643, 657, 658, 673, 675 on the ordinary
priority and 643, 644, 658, 661, 675, 676 on the reverse.
These are positions in one signed book. The first gap between
repayments fits inside seven pulse gaps. The next contains seven.

Let $X_1,X_2$ be the intervals at **2** between the three issues
paying $B,D,F$. Both have exactly the same signed word, starting
and ending with payment to 25. Let $Y_1,Y_2$ be the intervals at
**12** between the three issues paying $P,Q,R$. Each is seven
returns of the door to 25, or 21 issue gaps. They include different
numbers of receipts.

Suppose issue-to-booking delay repeats on these three payments in
each direction 2 → 25 and 12 → 25. The two delays may differ.
With strict dates preserving the observed order, in comparable units,

$$ X_1 < Y_1, \qquad Y_2 < X_2. $$

In particular **$X_2/X_1>Y_2/Y_1$**. Each reader can form its ratio
in its own units with free origin and constant positive gain.
If 2's two complete words take equal time, the first seven turns
at 12 must last longer than the second. Conversely, equal seven-turn
durations at 12 require the second word at 2 to last longer.
These two repeat hypotheses together exclude stationary delivery.

There is also a test with identical **full** local segments. At
each crossing compare the first interval on ordinary priority with
the second on reverse priority. The two chosen 12 segments match
including every intervening receipt, two in each. The chosen 2
segments also match, naming actual payers and payees. If those two
local durations at each sender repeat across settings in compatible
units, the inequalities contradict each other even if each link's
constant delay changes between settings. A dependence on the installed
priority or on earlier history remains possible.

**Controls.** The checker contracts every matched issue with its
receipt and verifies the graph of strict local orders is acyclic.
In a linear extension, place the issues at either selected sender
at successive integers and fill the other entries in the gaps.
A sufficiently small common positive delay added to all receipts
preserves strict order. Thus either sender's repetition alone fits.
With variable delays the checker keeps all directed comparisons
and interleaves the six marked issues at each crossing, starting
with 12 on ordinary priority and 2 on reverse. The augmented order
is acyclic. Put the marked issues at successive integers in this
order and insert the others. Both repetitions now fit. No measured
duration or change of propagation alone follows from these counts.

## When the supply ends

Use the [last trip of CLEAR](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_cycle/order_entropy/region/recurrent/clocked_sky/boundary_capacity/area_reading/survey_geometry/modular_cost/CLEAR.md#two-identical-prefixes-with-opposite-answers).
Remove 38 and keep the deposit. At seeds 404 and 2262 the four
interior books and the first 3,620 entries of 2 match for each
priority. The last launch, number 604, takes the same route through
7, 0, 65, 0, 33, 0, 7. At its **1,575th receipt**, before that
launch, 12 can predict whether 2 will pay 640 before the reply.

| Seed | Issues already made at 12 | Extra units left at 12 | Payment to 640 at 2 |
|---|---:|---:|---|
| 404 | 12,366 | 9 | Before the reply |
| 2262 | 12,369 | 6 | After the reply |

Compute the balance as $10800+1575$ minus the issue count.
The next issue at 12 pays 25 and funds that launch. To pay 2
again before the reply, 25 needs three more payments from 12.
This requires ten issues at 12 including the first one. A single
payment back from 25 arrives after the second of the four pulses.
Thus 12 can afford ten issues in the first case and only seven
in the second. At 404 the repayment reaches 25 with only **three**
intervening issues. At 2262 no repayment arrives. This is why
the seven-issue row needs continued supply.

Run `python3 -IBS outer.py` here. With the native model dependencies,
`python3 -IB outer.py --native` also rebuilds the original release
panel and the four end controls under both service traversals.
