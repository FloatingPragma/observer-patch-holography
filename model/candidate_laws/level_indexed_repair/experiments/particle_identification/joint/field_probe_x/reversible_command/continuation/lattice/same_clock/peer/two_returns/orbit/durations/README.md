# What does one extra grant change about P and D's clocks?

**2a and 2b · F can read the phase even when its timing counts stay the same.**
In 16 of the 32 [paired openings](../README.md), the grant preserves
every late interval between arriving P payments, both in F's receipt
counts and in F's operation counts. The same holds for D. In all 32 it
switches whether F reverses the order in which it replies to both.
That reversal tests a proposed calibration of the three observers.

Use the Level 202 width-five collar of level-indexed repair v0.1,
the reference law under test. At the [two placements](../../PLAN.md)
take the sixteen openings each, free and with one unit given to F
after group 16. Compare groups 25–104. The analysis reuses the settled
books. P and D each send to F once per triple of issues. Match
payments by the two endpoints and ordinal. The two receipts at F are
consecutive, codes 4 and 5. Their order is P then D at placement
$i=0$ and D then P at $i=1$.

## A reading from four intervals

F counts nine receipts in four consecutive intervals from P to P,
equally from D to D. Three intervals cost two receipts and one costs
three. Number them 0 through 3 and call the position of the three
$j$. Among the four starting groups F pays both P and D twice.
Set $b=1$ if F pays the same one first both times and zero otherwise.
The [phase](../PROOF.md) entering the first group is

$$r=3i-2(j+1)-b\pmod 8.$$

This formula agrees with the opening, grant and subsequent two steps
per group on all 4,864 overlapping windows. It is a check on these
books. The measured counts have no conversion to seconds here.

## When local words repeat

In 32 releases F always pays the same one first on the 40 joint
replies. In the other 32 it reverses order each time, two groups
apart. Across the latter 1,248 comparisons, **392 repeat both local
words** from issue to F through receipt of the reply. Each reversing
release has at least two such comparisons.

For instance take P 1728332, D 1727676 and F 1727667 with no extra
opening units and one grant after group 16. Operations count from one.

| Group | P issues and receives | D issues and receives | F receives D then P | F replies in order |
|---|---|---|---|---|
| 26 | 129–132, 0123 | 122–124, 234 | 115, 116 | D at 117, P at 119 |
| 28 | 139–142, 0123 | 133–135, 234 | 124, 125 | P at 126, D at 127 |

Suppose the observers compare durations in common units with additive
travel and handling times and strictly positive local gaps. In each
joint group let $A$ be P's local round trip minus D's and $W$ the same
difference for transit alone, counting both directions. On F's book
let $h$ be P's receipt time minus D's and $u$ its issue time to P
minus that to D. Subtracting the two handling spans at F gives

$$A=W+u-h.$$

At a reversal $|\Delta u|$ is the sum of three positive issue gaps
at F, one each of 0→1, 1→2, 2→0. In the example $\Delta u$ is minus
the sum of F's spans 117–119 and 126–127. **If the 4→5 gap and the
difference in round-trip transit stay fixed, the round-trip difference
must change by exactly this signed amount.** If each repeated word
instead costs the same as before and the 4→5 gap stays fixed,
$\Delta W=-\Delta u$. No synchronized origins are needed. The records
alone leave open which intervals vary.

## A lower bound for a periodic clock

Try a clock at F with one fixed position per code and period T,
allowing extra complete turns between events. The three forward
gaps 0→1, 1→2 and 2→0 taken together span at least T, whatever
the phase positions. Thus every reversal requires

$$|\Delta A|+|\Delta W|+|\Delta h| \ge |\Delta u| \ge T.$$

At least one of these three differences reaches T/3. In particular,
if the two repeated words always have their old durations and the
4→5 gap stays fixed, the transit difference must change by at least
a whole turn. Conversely, if transit difference and 4→5 gap are
stable and all three use the same period, at least one payee must
spend a different number of whole turns on its repeated word.
This test concerns periodic phases. The two assignments below
use a price per operation without fixing its phase.

## How much can the marks fix?

Assume only that each sender's 80 dispatches to F have a steady period,
with a common P to D period ratio $R$ across releases. Allow a fresh
relative origin per release. The complete strict causal order gives
**$77/79<R<79/77$**. At dispatch $n$ the latest preceding dispatch of
the other sender is $n-1$ if F paid this sender in the preceding
group and $n-2$ otherwise. The reader checks all paths. With D's
period one, write P's dates as $nR$ and D's as $o+m$.
For $D_j$ preceding $P_n$ and $P_k$ preceding $D_m$ the offset needs
$kR-m<o<nR-j$. Compare every lower and upper bound using marks
25–104. This suffices since the unmarked events of the finite order
can be inserted between compatible marked dates, with arbitrarily
small positive gaps.

A different test drops steady periods. Give all four measured
directions one unit of travel through group 104. At F let an issue
and a receipt cost respectively 8 and 8 units, or 12 and 4. Both
assignments extend strictly to every operation. In either case four
late dispatch intervals at P and D span 144 units. The difference
between P's and D's elapsed spans from one joint reply receipt to the
next alternates by sign with magnitude **24 or 36**, respectively.
It vanishes on the fixed-order control in both assignments.
An independent measurement of one such span difference would
distinguish these clocks even with the same mean period.

Run `python3 -IBS read.py` here. The [reader](read.py) checks both
archive digests, replays 64 releases and matches 1,240,315 deliveries
through settlement. It returns that count, the 392 comparisons and
the two open period bounds.
