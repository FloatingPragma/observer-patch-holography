# Five payments rule out two fixed clock conversions

**2a and 2b · Bounded Level 202, seed 1477 · OW-26 and OW-27.**
Observer 7 compares receipts with 18. Five signed payments force
their readings to alternate in order four times. **No choice of two
fixed modular intervals can give a common optical account if each
observer advances by fixed amounts per receipt and issue.** Each
observer can have its own weights, interval, origin and scale.
The test works within one history, with all travel and handling times
free. It tests a proposed way to read the clocks. OPH's theorem about
the modular flow on an interval retains its hypotheses.

[Original books](books.json.gz) · [New receipts](third.json.gz)
· [Replay](third.py) · [Native acquisition](third_native.py)

[Separate weights by gateway](TARIFFS.md) pass on receipts in these runs. [One extra relay](GATEWAYS.md) rules out a common conversion at every issue. [Pair 80](TRANSFER_CLOCK.md) tests the receipt comparison on a longer train.

## What the observers signed

Start with the [twenty pairs](README.md), pay 33 once (A), then
release at 7. For the two follow-ups pay 33 once each, clearing each
grant. Write $X_i$ for receipt $i$ at 7 and $Y_j$ for receipt $j$ at
18. A sender's receipt on the left precedes its issue of the named
ticket, which precedes the matching receipt at the other end.

| Earlier | Sender → reader | Ticket on this link | Later |
|---|---|---:|---|
| $X_{132}$ | 7 → 18 | 50 | $Y_{95}$ |
| $Y_{103}$ | 18 → 7 | 35 | $X_{140}$ |
| $X_{141}$ | 7 → 18 | 54 | $Y_{104}$ |
| $Y_{106}$ | 18 → 7 | 36 | $X_{142}$ |
| $X_{144}$ | 7 → 18 | 55 | $Y_{107}$ |

First try using each receipt as one modular increment. Compare
$X_i$ with $Y_{i-37}$ at $i=132,140,141,142,144$. The signs of
their differences in any strictly order-preserving translation are
$-,+,-,+,-$. At 142 use $Y_{105}<Y_{106}$. The offset 37 just pairs
indices for a mathematical test. It synchronizes no clocks.

## Why four changes are decisive

Suppose the dates assigned to these readings in one proposed optical
description are increasing functions $X(s),Y(s)$ of the paired
indices. On [one interval per observer](../../../../../../../../../../../../../../../../../../../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2180), with constant
modular step, they satisfy
$$
X'(s)=P(X(s)),\qquad Y'(s)=Q(Y(s)),
$$
where $P,Q$ are positive on the respective ranges and polynomial
of degree at most two. This includes bounded intervals, half-lines
and affine dates. Independent positive affine changes of either
index only rescale the coefficients. No equality of rates is needed.

The alternating signs force four distinct intersections by continuity.
Their four dates lie in the common image. There the difference of
the inverse functions has four zeros. By Rolle's theorem its
derivative $1/P-1/Q$ has at least three distinct zeros. Hence
$Q-P$ vanishes identically. The inverses then agree throughout
their overlap, inconsistent with a strict sign between intersections.
Only the proposed conversions need the smooth interpolation. The
observer data used here are five discrete comparisons.

## Giving issues their own weight

At each observer assign nonnegative weights to a receipt and an
issue, with positive sum. Require the conversion only at receipts.
Normalize each sum to one and write $a$ for 7's issue weight.
Counting the actual issues between receipts gives these indices
from the first pair.

| Receipt at 7 | Index $s$ at 7 | Index at 18 in the table | Compare instead at $4s/(4+a)$ at 18 |
|---:|---:|---:|---:|
| 132 | 0 | 0 | 0 |
| 140 | $8+2a$ | 8 | 8 |
| 141 | $9+3a$ | 9 | $9+3a/(4+a)$ |
| 142 | $10+3a$ | 11 | $10+2a/(4+a)$ |
| 144 | $12+3a$ | 12 | 12 |

At 18 each intervening gap contains one issue. The replacement
moves the third comparison later at 18 and the fourth earlier or
leaves them unchanged. Both preserve the strict signs for every
$0\le a\le1$. The four-crossing proof applies again.

**A check before intervention.** The shared earlier books alone
give $X_{131}>Y_{94}$, $X_{132}<Y_{95}$, $X_{133}>Y_{96}$,
$X_{135}<Y_{98}$ and $X_{136}>Y_{99}$. The replay checks the
five direct tickets, using the stronger credits 97 and 100 in
the third and fifth comparisons. The indices at 18 from 94 are
$0,1,2,4,5$. At 7 from 131 they are $0,1+a,2+a,4+a,5+a$.
Increasing the first argument at 7 to $a$ preserves the first
sign and makes the indices affine again. The obstruction already
exists before the source choice. It cannot identify gravity.

## Which readings actually change with the preparation?

In B move the single purchase at 33 to 52 before the release.
Keep the follow-ups identical within a comparison. These are the
results on all three openings and both service orders. Ordinary
books and copies registering 7 with 18 agree on the payments.

| Two follow-ups | Ticket 55 from 7 reaches 18 at 107 in A | In B |
|---|---|---|
| Both at 7 | first follow-up, issued at 143 | second, issued at 142 |
| Both at 33 | second, issued at 144 | second, issued at 144 |

With both at 33 the complete ordinary journal at 7 matches through
144. Let 18 use one unit per receipt for this comparison only. Then
$$
\begin{array}{ll}
 A:& Y_{103}<X_{140}<X_{141}<Y_{104}<Y_{106}<X_{142},\\
 B:& X_{140}<Y_{104}<Y_{105}<X_{141}<X_{142}<X_{144}<Y_{107}.
\end{array}
$$
In B, the payers of 104 and 141 carry the respective reports 140
and 105. The replay rebuilds them along the signed chains. Ticket
55 closes the last comparison at both ends without timing a launch
by apparatus order. In A the first gap at 7 is shorter than one
unit and the next exceeds two. In B the first exceeds one and
the next **three combined** take less than two. Thus 141 lies
before one third of 140–142 in A and after one third of 140–144
in B. A single change of units at 7 cannot reconcile these
fractions. With both follow-ups at 7 the weaker threshold on
140–142 still holds. The [earlier work angles](SIGHT.md) used a
different reference at 20.

**Feasibility control.** On each serial train from its opening,
assign one unit to every delivery and at least one to each wait.
Add the slack after every receipt at 18 up to the next such receipt
so all its periods equal twice the total number of transfers. This
fits the recorded order with irregular intervals at 7. Variable
modular increments can represent these dates, for example by
taking differences of log distance from an earlier endpoint on
a half-line. These fitted waits supply no physical timing law.

The next test is a rule for the varying increments from independent
local readings, withheld from the five comparisons. It must respect
these signs and the distinct passive reports. A paid contact need
not be a light signal, and the source purchase measures directed
work. A physical interval, source mass and bent optical bearing on
the same preparation remain open.

Run `python3 -IBS third.py` for the archive and `python -IB third_native.py`
with the simulator dependencies to repeat the two service orders.
