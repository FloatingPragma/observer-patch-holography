# A payment at 52 predicts a direction at 18 and an order at 7 and 9

**2a and 2b · Bounded Level 202 · seed 1477.** Which direction does
observer 18 assign to the first arrival? Which of 7's two successive
receipt intervals encloses two ticks of 9? On [this pair](README.md)
one purchase at 52 on a copy distinguishes the two answers together.

| After twenty pairs | Funded turns at 52 through its first payment to 33 | At 18, first payer at 104 relative to the reference door at 107 | At 7, interval around 9's receipts 76 through 78 |
|---|---:|---|---|
| A, one unit at 33 | 1 | 7 relative to 9, 78.1132° | 141–142 |
| B, one unit at 52 | 3 | 9 relative to 9, 0° | 140–141 |

These are work angles between **local contacts**. The zero means
same door. The different paths were already known. The new readings
are the cost at 52, the work ruler at both arrivals and six passive
registrations checking the two clocks. All three openings and both
service orders reproduce the table. The trials are deterministic
controls, with one opening a routed replacement.

[Measurements](sight.json.gz) · [Replay](sight.py) · [Native purchases](sight_native.py)
· [Why equal delivery remains testable](BRACKET.md)

## Read the source before launching

After the extra unit clears, use a separate copy. Fund 52 one unit
per turn and serve just that buyer. Its neighbours confirm the
three payments in order 33, 79, 35 in A and 79, 35, 33 in B.
The next door is the same one that responds to 33 at 52's credit
66 on the untouched release from 7. This price measures directed
service. It need not be the energy of the buyer or a source mass.

On other copies stop at 18's first receipt on each release, first
from the signal launched at 7, later from the reference launched
at 20. The unprobed continuations exactly reproduce the earlier
journals. Buy 2,880 units separately at 18, 7, 35 and 9. For the
[local reader](../sky/LOCAL.md) only 18's own record, the grant
labels and matched cuts are required. Its six squared ranges have
errors bounded by two counts radially and four across, in units
of 1/8,640. The neighbours' books confirm all 72 comparisons.

For squared ranges $a,b$ from 18 to 7 and 9 and $c$ between 7 and 9,
use $\cos\theta=(a+b-c)/(2\sqrt{ab})$. At both cuts in both arms
the local bounds on this door angle lie inside 78.066°–78.169°.
Every four-book Gram matrix is positive definite. The [three radial
readings](../sky/RADIAL.md) also predict all 36 transverse squared
ranges to within **five** counts against an allowance of twelve.
The frame uses the same three named contacts throughout. The
reading tests neither a transported orientation nor a distant
light ray. A different incoming route suffices.

## What forces the change on the two clocks?

Write $X_i$ for receipt $i$ at 7 and $Y_j$ for receipt $j$ at 9.
In the ordinary runs the complete books at 7 and 9 each match
across A and B. For each receipt in the windows below, identify the
sender by ticket and read its latest report of the other observer
on a passively registered copy. In the archive each row gives
receipt, sender, ticket number, sender credit and reported credit.
The replay also reconstructs each mark by carrying the maximum
known credit along matched payments starting in the earlier train.
No credit preceding the train can reach the reported numbers.

| Reader | First credit | Last | Foreign credits witnessed by the respective payers |
|---|---:|---:|---|
| 7 | 132 | 142 | 67, 70, 70, 70, 73, 73, 74, 74, 74, **74 or 78**, 78 |
| 9 | 70 | 79 | 132, 135, 135, 135, 137, 137, then **141 or 140** four times |

The first choice in each bold entry is A. Each report gives a
strict predecessor, with no converse inferred from missing reports.
Thus A gives $X_{141}<Y_{76}<Y_{78}<X_{142}$ and B gives
$X_{140}<Y_{76}<Y_{78}<X_{141}$. These are statements of witnessed
order. No launch number or service step measures elapsed time.

For a proposed common account, translate the receipts into increasing
dates in any one observer's comparison units. Write $X(i,j)$ and
$Y(i,j)$ for differences of these dates. The earlier reports and
the reversal give

$$
\begin{array}{ll}
 A:& Y(70,76)>X(133,141),\quad Y(73,76)>X(136,141),\\
 B:& X(135,141)>Y(71,78).
\end{array}
$$

In A alone, five intervals at 7 fit inside three at 9, yet the
next interval at 7 contains two at 9. Uniform spacing on both
clocks is impossible even if the two tick sizes differ.

## How much variation can a new clock origin hide?

First suppose each duration assigned from the same ordinary local
book transfers unchanged, with any separate origins for each clock
in each trial. A common change of units per trial cancels. This
hypothesis allows a different price for **every** gap. Subtraction
of the three inequalities gives

$$
\begin{aligned}
Y(70,71)&>X(133,135)+Y(76,78),\\
X(135,136)&>Y(71,73)+Y(76,78).
\end{aligned}
$$

Let $x,y$ be the smallest gaps on the two clocks. Let $M$ be the
larger of their two within-clock longest-to-shortest ratios. Then
$M>\max(2+2x/y,4y/x)\ge4$. The bound is sharp. The replay checks
affine lists of gaps approaching four, even imposing the apparatus
order between successive releases. This is a necessary variation
in a proposed translation. It does not date any event by itself.

There is a stronger check if the past keeps its meaning. The
interval from $Y_{70}$ to $X_{133}$ is an earlier witnessed span.
If all local gaps transfer, that span must be longer in B than A
by **more than** $Y(76,78)$, since $X_{141}$ moves from before
$Y_{76}$ to after $Y_{78}$. Preserving this one past comparison
therefore rules out transferring all gaps. Conversely, keep the
earlier dates and change just $X(140,141)$ from 1 to 5. The replay
gives positive dates for all other gaps unchanged, respecting even
release order. Those dates are a control in arbitrary units.

## What if the relative rate also changes?

Allow a separate constant rate change for each observer across
trials. Choose units so X gaps still transfer and B's Y gaps are
$b$ times A's. Normalize the shortest X gap to one. Let $y$ be
the shortest Y gap in A and $D=Y(73,76)$ there. The B bracket
around $X(133,135)$ gives $by>2/M$. In A, $X(135,136)$ contains
$Y(71,73)$, so $2y<M$. Comparing $X(135,141)$ across arms gives

$$ M+(1-b)D>4by. $$

For $b\ge1$ this requires $M^2>8$. Otherwise $D\le3My$, so
$M+3M^2/2>(4+3M)2/M$. Thus even this freedom requires **$M>r$**,
where $r=2.219030821833\ldots$ is the positive root of
$3r^3+2r^2-12r-16=0$.

For these reported comparisons alone the bound is sharp. Put
$b=4/r^2$, $s=r^2/2$, $u=2+4/r-r$. Starting at 132 and 70, take

$$
\begin{aligned}
X &: (1,1,1,r+e,u,1,u,1,r+e,r+e),\\
Y &: (s+e,r/2,r/2,s+2e,s,s,r/2,r/2,s).
\end{aligned}
$$

Multiply the Y gaps by $b$ only in B. Set $Y_{70}-X_{132}$ to
$3-s-e/2$ in A and $1-e/2$ in B. At $e=0$ the only tight marks
in A are at X136, X142, Y71 and Y76. Their slacks grow at rate
$1/2$. In B the tight marks X133, X141, Y71 and Y74 have positive
slopes $1/2,5/2-3b,b-1/2,3b-3/2$ respectively. All other
within-window mark slacks exceed 0.12 at zero. Hence sufficiently
small positive $e$ works. The exact rational check achieves
$M<2.2190311$. This last control uses only the indicated reports
and local order. It allows events on separate purchases to shift
when no report orders them.

**Next comparison.** A translation preserving the common earlier
span needs some change in how local intervals are read across
preparations. Compare 7's first return against an independently
timed interval at 9 and bound 18's [turnaround waits](BRACKET.md).
The price and angles alone leave delayed service compatible with
these observations. No physical speed, time dilation, gravitational
mass or inverse-square attraction is inferred.

Run `python3 -IBS sight.py` here for the archived checks. With
the native simulator and NumPy, `python -IBu sight_native.py`
repeats the purchases, matches six registrations to each ordinary
continuation, checks both service orders and verifies the archive.
