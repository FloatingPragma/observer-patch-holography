# How much can the two trip scales differ?

**2a and 2b · level-indexed repair v0.1 · complete Level 4 sphere.**
A receiver reports two returns in one intake. Suppose the
underlying scores can differ by an unknown amount and still
give that reading. The original three choices allow a relative
gain anywhere between **1/4 and 4**. Seven choices on each trip
narrow that interval to **2/3 through 3/2**, with both endpoints
excluded. These bounds are sharp for the stated additive
description. A calibration in physical time and the final law
remain open.

[Plan](SEVEN_PLAN.md) · [Books](seven.json.gz) · [Native runs](acquire_fork.py)
· [Replay and counterexamples](seven.py) · [Original test](NESTED.md)

## Readings

Use the same [four postings](NESTED.md#what-the-two-observers-read).
At 4452 compare X at setting i with Y at j. At 4468 compare a
reference at k with a route containing X and Y in succession.
Use a separate opening for each receiver. As before, each pair
of trips runs first in sequence on a control copy, then side
by side on another.

| Receiver | First earlier | Same intake | Second earlier | Predicted sign | Misses |
|---|---:|---:|---:|---|---:|
| 4452 | 21 | 7 | 21 | $i-j$ | 0 |
| 4468 | 294 | 49 | 294 | $k-i-j$ | 0 |

Both priorities and both traversal orders agree. The two
serial paths from 4452 match their portions in the 4468
serial records payment for payment. Now four payments lead
in and six lead out. In the parallel comparison the reference
can return before these portions finish. Only the prefixes
through the first return are compared with the serial paths.

The payment counts explain all readings on this menu. Each
trip from 4452 takes 2 to 14 payments in steps of two. At
4468 the reference takes 14 to 38. These are designed routes.
The proof below uses only the recorded signs. It treats the
original and new menus separately.

## Allow a window at each receiver

Use scores $X_i-Y_j$ and $T_k-X_i-rY_j$. Here $r=g_Y/g_X>0$
after dividing the outer score by the gain of X. Allow all
individual scores to vary freely with their own setting. Keep
the gains fixed. Receiver I at 4452 and receiver O at 4468
report balance within respective half-widths $h_I,h_O$. A
negative or positive report lies strictly outside. A fixed
offset in either window can be absorbed into the scores.
Let u and v be the smallest magnitudes outside the respective
windows, so $u>h_I$ and $v>h_O$.

For either symmetric menu it suffices to study odd score lists.
Replace $X_i$ by $(X_i-X_{-i})/2$, and likewise for Y and T.
The signed inequalities at opposite settings give the same
lower bounds u and v after reflection and averaging. Balances
stay within their windows. The centre scores are now zero.
Keep r fixed in this argument.

## Seven choices

The diagonal inner balance at 3 and the outer balance at
$(-3,3,0)$ give

$$
rY_3 \le X_3+h_O \le Y_3+h_I+h_O < Y_3+u+v .
$$

At the inner setting $(2,3)$, $X_2\le Y_3-u$.
The outer settings $(2,1,2)$, $(2,-1,0)$ and $(-2,3,2)$
give three positive lower bounds after taking the indicated
signs.

$$
X_2+rY_1-T_2\ge v,\qquad
X_2-rY_1\ge v,\qquad
X_2-rY_3+T_2\ge v .
$$

Adding eliminates both $T_2$ and $Y_1$. Thus
$rY_3\le3Y_3-3(u+v)$. Add three times the earlier strict
bound to get $4rY_3<6Y_3$. The inner sign at $(0,3)$ gives
$Y_3>0$. Exchange X and Y and divide the outer scores and
window by r to get the reciprocal bound.

If each half-width is at most a fraction $\rho<1$ of its
own smallest unbalanced magnitude, the first inequality
strengthens to $rY_3\le Y_3+\rho(u+v)$. Together with
$3(u+v)\le(3-r)Y_3$ it gives $r\le3(1+\rho)/(3+\rho)$
and the reciprocal bound.

**Sharpness.** For $1\le r<3/2$, put $w=3(r-1)/2$. Use

$$
X_i=ri-w\,\operatorname{sgn}(i),\quad Y_j=j,\quad T_k=rk .
$$

Both half-widths can be w. Inner diagonal errors have
magnitude at most w. The closest off-diagonal difference has
magnitude at least $1-(r-1)/2>w$ with the required sign.
Indeed the three positive X scores are $1-(r-1)/2$,
$2+(r-1)/2$ and $3+3(r-1)/2$. Outer errors from
$r(k-i-j)$ have magnitude at most w, and $r-w>w$. Exchanging
the roles covers $2/3<r<1$. Unequal gains can therefore
produce every observed category. Both smallest unbalanced
magnitudes equal $(3-r)/2$, so both fractions equal
$3(r-1)/(3-r)$. This attains the stated limit at known
resolution.

## Why the first menu was less restrictive

For the three original choices write $\rho_I=h_I/u$ and
$\rho_O=h_O/v$. On the odd lists $Y_1\ge u$ and $X_1\ge v$.
The inner diagonal and outer crossed balances give

$$
rY_1\le X_1+h_O\le(1+\rho_O)X_1
\le (1+\rho_O)(1+\rho_I)Y_1 .
$$

Again the reciprocal bound holds. Both endpoints for fixed
ratios are attained. Set $c=1/(1+\rho_I)$, $d=1+\rho_O$,
$X_i=i$, $Y_j=cj$, $T_k=dk$, $r=d/c$. The largest balanced
magnitudes are $1-c$ and $d-1$. The smallest unbalanced
magnitudes are c and one. Allowing the ratios to approach
one gives the open interval $(1/4,4)$.

## What if balance means a shared sampling interval?

A different detector can put two close arrivals in adjacent
intervals and two more distant arrivals together. Suppose
each receiver samples both arms in consecutive unit intervals
with a common phase fixed there across the menu. Round each
score separately to its interval and compare the integer
labels. Allow different units at the two receivers. This is
another interpretation of the records. The law supplies
intakes but assigns them no physical duration.

In this model the same seven choices allow exactly
$25/42<r<42/25$. To see this, write A and B for the ranges
of X and Y in inner units. Each inner diagonal balance puts
the two scores in the same interval. The corresponding
interval labels strictly increase over the seven settings.
If the extreme labels differ by $D\ge6$, then
$A/B<(D+1)/(D-1)\le7/5$.

At the outer receiver every composite occupies the same
interval as its reference at $k=i+j$. For fixed j the
seven composites occupy strictly increasing intervals.
Hence $g_X A>5$ in outer units. The two opposite extreme
pairs with zero sum share one interval, giving
$g_Y B<g_X A+1$. Thus
$r=(g_Y B/g_X A)(A/B)<(6/5)(7/5)$. Exchange X and Y
for the lower bound.

For $0\le t<1/6$ take intervals centred on integers and put

$$
X_i=(1+t)i,\quad Y_j=(1-t)j,\quad
g_X=(1-t)/(1+t),\quad g_Y=1/(1-t),\quad T_k=k .
$$

The inner scores round to i and j. The outer composite
$(1-t)i+j$ rounds to $i+j$. The ratio
$(1+t)/(1-t)^2$ increases continuously from one to the
excluded upper limit. Swapping the two arms covers the
rest. Neither this conversion nor fixed difference windows
are forced by the signed postings.

## What more settings could establish

Return to the fixed difference windows. With indices from $-m$ to m and all sums tested, $Y_m\ge mu$
and $X_m\ge mv$. For the first bound, compare each pair of
Y settings two apart with the intervening X. For the second,
compare each pair of X settings two apart with the intervening
reference at $j=0$. Each increase is at least twice the
relevant margin. Start at zero for even m and use
$Y_1\ge u$, $X_1\ge v$ for odd m. The same two balance
inequalities give $r<(1+1/m)^2$ and the reciprocal bound.
This general bound need not be sharp. It implies equal
gains for a single fixed ratio passing arbitrarily wide
menus. Only the finite menus above have been tested.

The restrictions depend on additive scores and stable
receiver windows. A nonlinear detector or a different window
at each setting would require another test. Agreement in
payment counts alone cannot determine the duration per payment.

Run `python -IBS seven.py`. Repeat with `python -IB acquire_fork.py seven`.
The decompressed SHA-256 is
`0611a4cde48cf44210570307da3426b39a1195b5a934e39ff8ebd33c0d6f33fb`.
