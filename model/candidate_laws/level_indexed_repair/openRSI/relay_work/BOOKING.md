# How early could a signal have reached the desk?

**2b · OW-27 calibration · Bounded Level 202 · seed 1486.**
The [six-link comparison](CYCLE.md#a-line-can-fail-even-without-mixed-intervals)
rules out a static line when every recorded transfer measures travel.
A hidden delay at each end changes the answer. On **all 168 histories**
the same local intervals fit a line once that delay reaches a sharp
threshold. This gives a way to challenge the line using a local
measurement of intake.

Use the tight example in [the earlier test](CYCLE.md). Observer 38's
receipt gap is 200,000 fine units. The half round trips on
38 → 23 → 10 → 3 → 8 → 21 → 38 are 40,010 on the first edge and
40,000 on the others. These numbers are supplied calibration controls.
The signed tickets, local order and circuit are [records](spans.json.gz).
The fine unit has no assigned duration in seconds.

| Intervals each observer can compare | Smallest maximum cost per end compatible with a static line | If all the delay occurs at intake, how early must some signal be present? |
|---|---:|---:|
| Every local interval, including issue to receipt | 2.5 | At least 4 units before the preceding issue |
| Separate lists of issue intervals and receipt intervals, with interleaving | Strictly above 1.5, arbitrarily close | More than 3 units before the preceding issue, arbitrarily close |

The last column concerns an issue immediately followed by a receipt
in the book. A signal can wait unrecorded while its observer handles
an earlier job. If intake cannot start before that issue, the line
fails in this detector model. A bound on this overlap would suffice
even when the two lists lack a common origin.

## The detector model and a check that survives it

Allow each observer $v$ a repeatable dispatch delay $a_v$ after its
issue and an intake delay $b_v$ before its receipt, independent of the
other endpoint. Both are nonnegative. Write $c_v=(a_v+b_v)/2$.
The trip in one direction is $a_u+\ell_{uv}+b_v$, with $\ell_{uv}$
the reciprocal flight time, equal to distance in the proposed static
account at unit signal speed. This allows overlapping work and
signals addressed past intervening observers. Recorded turnaround
from receipt to the next issue is **already** accounted for separately.

For both four-leg replies 38 → 23 → 40 → 23 → 38 the hidden term is
$2c_{38}+4c_{23}+2c_{40}$. It cancels upon subtraction. A change in
the corrected total between these two journeys would therefore
require changing travel or a failure of repeatable handling. The
two turnaround measurements in [REPLIES](REPLIES.md) still identify
the recorded round trips. Their individual flight parts remain free.

For the six-edge circuit each half round trip contains $c_u+c_v$.
This cancels in the alternating sum. The forward minus reverse
difference also cancels every endpoint delay. Thus the two
[origin-independent comparisons](CYCLE.md) retain their flight
interpretation under this whole class of delays. They do not
determine individual flight times. Door-dependent intake would
need a separate test.

## Why a line has a sharp threshold

Write $d_i$ for the original six half round trips. If all local
intervals are fixed, put $h_v=0$. With only separate lists, let
$2h_v$ be the shift of the receipt list relative to the issue list.
The two opposite one-unit gaps at each circuit home force
$|h_v|<1/2$. Then for each consecutive pair $u,v$,

$$ \ell_i=d_i+h_u+h_v-c_u-c_v. $$

A line requires signs $s_i=\pm1$ with $\sum s_i\ell_i=0$.
Reverse all signs if necessary so $\sum s_i d_i>0$. Its minimum
is 10. Unbalanced choices give at least 79,990, too large for
any of the costs near the thresholds. With three signs each, at
most two vertices have both adjacent signs positive and at most two
have both negative. Each such vertex has coefficient $+2$ or $-2$.
The others drop out. Write $C=\max c_v$. The largest possible
reduction of 10 is therefore at most $4C$ with fixed intervals
and strictly less than $4C+4$ with separate lists. This proves
the cost bounds. The [replay](booking.py) checks all 64 choices.

For intake alone, $a_v=0$ and $b_v=2c_v$. The shortest recorded
issue followed by receipt takes $1+2h_v$. If the signal can arrive
at most $K$ units before the preceding issue, then
$c_v-h_v\le(1+K)/2$. The negative coefficients contribute
at most zero at fixed dates and strictly less than two with separate
lists because $h_v-c_v<1/2$. Thus the total
reduction is at most $2(1+K)$ with fixed intervals and strictly
less than $2(1+K)+2$ with separate lists. These give the last column.

## Two accounts of the same tickets

Choose $0\le p<1/2$. Translate issues by $-h$ and receipts by $+h$,
using $h=-p$ at 23 and 10, $+p$ at 8 and 21, zero elsewhere.
Set $c=2.5-2p$ at 23 and 10, zero at the other circuit homes.
The corrected lengths close with signs $+++---$. Put 38 at zero
and follow these signed lengths. Place 40 to the left of 23 and
19 to the right of 8, with $c_{40}=0$ and $c_{19}=1$ to keep the
branches distinct. No two observers coincide.

Choose dispatch and intake both equal to $c_v$. This exactly
reproduces the new dates. Translating each entire local clock by
$+c_v$ instead gives **intake only**, of duration $2c_v$.
The largest lead before the preceding issue is $4-2p$.
For $p=0$ every local interval is preserved. As $p$ tends to
one half the other two bounds are approached with strict order.

Run `python3 -IBS replies.py`. The [checker](replies.py) uses
$p=0$ and $p=0.499999$, checking both accounts on 166,152 matched
transfers at each setting. The geometric interpretation still
requires a calibrated signal and independently checked intervals.
No dimensional or gravitational conclusion follows from ticket
order alone.
