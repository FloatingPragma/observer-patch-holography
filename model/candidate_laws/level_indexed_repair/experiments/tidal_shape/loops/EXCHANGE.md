# What can two observers say if every message can wait?

**2a and 2b · Bounded Level 202, seed 1477, q97.** After the
[release from 7](SOURCE.md) take copies at receipt 57 of observer
18. Give two units to 12. Read both directions between observers
12 and 27. Even with a separate positive delay for each payment,
**at least one observer needs a gap more than twice another**
when translating these receipts to comparable dates.

## Six receipts show why

On preparation A, write $X_i$ for the translated date of receipt
$i$ at 27 and $Y_j$ for receipt $j$ at 12. Their own books imply

$$
 Y_{155}< X_{106}< X_{108}< Y_{156}< Y_{158}< X_{109}.
$$

For example, after receipt 155, observer 12 pays 27, who receives
that payment at 106. After 108 the return reaches 12 at 156.
After 158 the next payment reaches 27 at 109. Message identity
uses each directed door's order. Every cross-observer inequality
uses a payment. Each other inequality is between local receipts.

Consequently one gap at 12 contains two at 27 and a different gap
at 27 contains two at 12. Write $s_X,s_Y$ for the longest divided
by shortest gap **within each book** over the tested spans. The
product exceeds four. No choice of two constant tick sizes works.
No common time origin, instantaneous relay or reciprocal travel
time was used.

These are constraints on a proposed translation of observer
readings. Dates are auxiliary variables preserving witnessed
order. The result is compatible with locally uniform proper clocks
if their conversion into the compared dates varies. It identifies
neither which clock varies nor a gravitational cause.

## What the complete comparison permits

Retain the directed ordinals on the 27–12 link and local receipt
counts at issue and receipt. If an issue precedes the first new
receipt, use the last local receipt at the cut as its lower bound.
Omit other door identities, forwarded
pages and other observers' histories. The thresholds below are
sharp **for this projection**. The three preparations A, B and C
are [the same source choices](SOURCE.md). A and C agree up to
a shift of one receipt at 27.

| Purchase after the cut | A | B | C |
|---|---:|---:|---:|
| Two at 12 | $s_Xs_Y>4$ | $>4$ | $>4$ |
| Seven each at the six ring homes | $>84/65$ | $>3$ | $>84/65$ |
| Seven each at the twelve homes | $>5/2$ | $>12/5$ | $>5/2$ |

In the last row there are 37 deliveries **each way**. The
[one-way test](../../../openRSI/switch/GAPS.md) needed constant
affine transfer and gave lower limits $5/2,6/5,5/2$. The two-way
comparison relaxes that assumption. On B it also doubles the
lower limit. The three experiments have different continuations.
They place no requirement on the relative rates between runs.

## Why these limits are sharp

Write $(x,y)$ for an issue after receipt $x$ at 27 that arrives
at receipt $y$ of 12. For a payment the other way write $(a,b)$
for the arrival at 27 and the prior receipt count at 12.
The only cross inequalities are $X_x<Y_y$ and $Y_b<X_a$.
In the projected account an issue can always be placed just
after its preceding local receipt, in order, before both its
delivery and the next local receipt. Other local entries fit
strictly between dates. This claim concerns the order constraints.
Extending a changed order to a legal new settlement is a separate
question.

Reject $a\le x$ and $b\ge y$ together. For the other pairs set

$$
 L=\max_{b>y}\frac{b-y}{a-x},\qquad
 U=\min_{a<x}\frac{y-b}{x-a}.
$$

Both sets are nonempty and $L>U>0$ in these tests. If the two
gap intervals are $[l_X,h_X]$ and $[l_Y,h_Y]$, nesting gives
$h_X/l_Y>L$ and $l_X/h_Y<U$. Hence $s_Xs_Y>L/U$.
For example on B with twelve buyers, the forward and reverse
pairs $(176,226),(177,228)$ force $L\ge2$.
The pairs $(198,247),(192,242)$ force $U\le5/6$.
The replay checks every pair and finds equality for both extrema.

For sufficiency choose $H>L$ and $0<D<U$. First make X uniform
with spacing $H$. For Y use

$$
 Y_t=\delta+\max_{(x,y)}
    \{Hx+\min(t-y,(H/D)(t-y))\}.
$$

Every consecutive gap lies in $[1,H/D]$. Each forward
inequality holds for positive $\delta$. At each reverse
constraint $t=b$, every term before adding $\delta$ is
strictly below $Ha$ by the two slope bounds or by order.
Choose $\delta$ half the smallest remaining margin.
Interchanging the clocks gives a second solution with Y uniform
at one and X gaps in $[D,H]$. For example the same envelope
uses lower and upper X slopes $D,H$ on the reversed pairs.
Interpolate the two schedules. For any $D\le z\le H$ this
gives X gaps in $[z,H]$ and Y gaps in $[1,z/D]$.
Thus every split of the spread allowance is possible arbitrarily
close to the threshold from above. Equality contradicts a strict
message inequality.

## Hide one return

On the twelve buyers remove one arrival count at 27. Retain the
corresponding issue count at 12. At 27 keep only the other
27–12 arrival counts and counts preceding its own payments to 12.
In particular the answer cannot be filled in by subtracting
a list of other named senders. Enumerate every integer strictly
between the neighbouring retained arrivals and apply the theorem.

| Arm | Missing ordinal from 12 | Possible arrival counts at 27 | Required spread product, in order | Recorded |
|---|---:|---|---|---:|
| A | 26 | 174, 175, 176 | $>5/2, >3/2, >3/2$ | 174 |
| B | 27 | 177, 178, 179 | $>12/5, >8/5, >8/5$ | 177 |
| C | 26 | 173, 174, 175 | $>5/2, >3/2, >3/2$ | 173 |

For instance a proposed product cap of two fits the retained
comparisons on all three arms and predicts one of the later two
counts each time. Every actual return rules it out. Without that
cap three counts remain possible on each reduced transcript.
The test is retrospective. The ordinals were selected for their
timing leverage after inspecting these runs. This rules out a
calibration class and leaves the exact return underdetermined
by that restricted information.

## How accurately must a phase test control the waits?

Suppose a proposed calibration uses [the aligned free returns](../ECHO.md#a-smaller-test-with-only-two-moving-tips)
throughout each interval. At each observer let the largest common
echo multiplier divided by the smallest be at most $h$ during the
test. Keep the conversion to compared dates affine at each observer.
The inferred phase rate acquires the square of the multiplier
up to a constant. Integrating its reciprocal can distort each
observer's gap ratio by at most $h^2$. Thus with measured spread
product $P$ the actual product cannot exceed $Ph^4$ from this
error alone. A timing hypothesis with $Ph^4\le L/U$ fails.
For example $P=1$ and $h=5/4$ give $625/256$, below the twelve-buyer
A threshold and above B's. Include all other measurement and
conversion errors before applying this bound. The example specifies
an instrument tolerance. The q97 measurements have no such echo
bound yet.

Run **python3 -IBS exchange.py**. The [reader](exchange.py)
replays the [nine archived purchases](source.json.gz), checks
the nine thresholds and constructs strict rational dates within
0.001 of the limits, including for every allowed insertion.
The next independent test is to measure the relevant local gap
ratios, for example with [two free returns](../ECHO.md), and
establish the conversion across observers. No such free-return
calibration is presumed here.
