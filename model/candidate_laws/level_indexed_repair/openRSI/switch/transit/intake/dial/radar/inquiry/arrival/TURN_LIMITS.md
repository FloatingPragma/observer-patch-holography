# How even can 40’s turns be?

**2a and 2b · bounded Level 202, seed 1486 · OW-26 and OW-27 calibration.**
Observer 38 registers 21 and has the same journal across the active
schedules. Suppose its interval ratios transfer, and each link
40 → 23 and 23 → 38 has constant total delivery within each run.
How much must the lengths of successive turns at 40 vary?

**The exact threshold for the two-link test lies between 1.12153341053
and 1.12153341054.** Above the threshold all 80 windows across all 17 shifts
can agree. At or below it they cannot. Thus in at least one run the
longest turn must exceed the shortest by more than 12.1533%. This is
a limit on proposed clock readings. The records alone do not say which
observer’s rates or deliveries change.

[Preparation and nine schedules](../../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/PHASE_CLOCK.md)
· [Exact replay](turn_limits.py) · [Rational entries](turn_limits.json)

## One extra reading

Use the 272 active settings of the linked comparison. Index 38's
receipts from 23 by their entry numbers $j$. Let $c_j$ count 40's
working payments received by 23 before its matching issue to 38.
A turn at 40 is the interval between two successive such issues by 40.
In each copy let $p_k$ be the translated date of 40's issue $k$ plus
the two constant delays. The signed order at 23 gives
$p_{c_j}<T_j<p_{c_j+1}$. Here $T_j$ is 38's date, normalized by
$T_{129}=0,T_{233}=1$. Only the interval ratios at 38 must transfer.
The scale, origins, delays and turn table at 40 may change per copy.

If the shortest turn in these units is $l$ and the longest at most
$Rl$, each pair $i<j$ with $d=c_j-c_i$ requires

$$
(d-1)l < T_j-T_i < (d+1)Rl.
$$

Write $S_j=1-T_j$. On shifts 0, 2, 4, 6, 8 use gaps from 129 to
141 to 153 to 165 to 177 to 189 respectively. Each gap on its own
shift is shorter than $7Rl$. The tail to 233 exceeds $l$ times
61, 53, 45, 37, 29 respectively. Dividing each gap by the following
tail gives

$$
S_{141}>61/(61+7R),\qquad S_{189}>A S_{141},
\qquad A=\prod_{v\in\{53,45,37,29\}}\frac{v}{v+7R}.
$$

**Include entry 131.** On shift 0 the count advances five from 131 to
141. Thus $S_{131}<(1+6R/61)S_{141}$. On shift 10 it advances 39
from 131 to 189 and six from 189 to 201. Hence

$$
S_{201}>S_{189}-(7R/38)(S_{131}-S_{189})>B S_{141},
\qquad B=A(1+7R/38)-(7R/38)(1+6R/61).
$$

Work back from 233 using 225, 213, 201 on shifts 16, 14, 12.
The preceding spans exceed 63, 55, 47 shortest turns, while the
gaps are shorter than 5, 7, 7 longest allowed turns. This gives

$$
T_{201}>H=\frac{63}{63+5R}\frac{55}{55+7R}\frac{47}{47+7R}.
$$

Let $r$ be a zero of $H+61B/(61+7R)-1$ in the stated bracket.
The rational replay proves opposite endpoint signs and $B>0$ there.
At $R=r$ the strict bounds force $S_{201}+T_{201}>1$. This excludes
every smaller cap as well.

## Why every larger cap works

First allow equality at $r$. Set the gaps and tails above to their
limiting ratios, including $T_{131}=T_{141}/7$. The two expressions
for entry 201 agree by the equation defining $r$. On each even shift
choose $l$ by equality in its long span, using 131 to 189 on shift 10.
This accounts for nine lower equalities and ten upper equalities.
The remaining 69 dates and eight odd-shift values of $l$ are the
integers in the linked file divided by ten million. They came from a
linear fit for slack outside the equality cases. The replay needs no
optimizer. It bounds the dates at both ends of the rational bracket
and checks every other inequality strictly, 53,720 pairs in total.

For any $R>r$, multiply each $l$ by $(1+r/R)/2$. The lower limits
decrease for $d>1$ and upper limits increase. All dates are strictly
increasing, so the lower limit for $d=1$ also holds strictly.

To see that the pair tests suffice, take a small positive $e$ below
every remaining slack and below $l$. Use the adjusted $l$ and put
$g(z)=lz$ for $z\ge0$, $g(z)=Rlz$ otherwise. Within each copy take

$$
p_k=\max_j\{T_j+e+g(k-c_j-1)\}.
$$

Every term increases by between $l$ and $Rl$ per turn, so the maximum
does too. Its own term gives $p_{c_j+1}>T_j$. At $c_j$, every term
is below $T_j$ by the pair tests, using the lower bound for earlier
entries and the upper bound for later ones. This constructs the
required windows. It also shows that the bracket contains only one
threshold.

## What if the interval ratios at 38 only approximately transfer?

Allow each trial at 38 its own unit. Suppose one set of positive
reference intervals can be stretched by factors between $a$ and $aD$
within each trial, where $a$ is free per trial. This applies to sums
of consecutive intervals as well. Dividing the lower pair bounds by
$aD$ and the upper ones by $a$ gives the original test with minimum
$l/(aD)$ and cap $RD$. **Constant delivery therefore requires $RD>r$.**
For example, a 10% limit on turn variation at 40 would require more
than 1.95% variation in stretch at 38. This is a necessary test. The
sharp construction above concerns exact transfer at 38.

Run `python3 -IBS turn_limits.py` here. The result covers just these
two links with arbitrary waiting at 23. Matching all other contacts,
selecting an elapsed clock from the observer records and separating
travel from handling remain open. Requiring one transferable turn
table at 40 is a stronger, separate test.
