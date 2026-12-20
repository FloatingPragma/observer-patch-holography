# Closest points of home patches 13 and 5

All four [Relay deliveries](../signal.npz) give faces 13, 5, 14 and 19 as
$(3,6,8)$, $(1,5,9)$, $(3,8,9)$ and $(9,8,1)$ in the faces array read by
[signal_pair.load()](../signal_pair.py) with the [receiver seals](../signal_receipts.json).
Assume the [regular round chart](../../unison/round_screen/geometry.py).
Write $v_i$ for a unit corner vector. The closed patch of a home consists
of the radial projections onto radius $R$ of all convex combinations of
its three corners.

**Quick bound.** Put $c=1/\sqrt5$. Projection on $v_6$ gives $(c,1,c)$
on the corners of 13 and $(-c,-1,-c)$ on those of 5, since $v_5=-v_6$.
A convex combination has norm at most one, so normalizing only increases
the absolute projection. Every chord between the patches has length at
least $2cR$.

**Sharp bound.** Maximize the dot product of the two unit directions.
A positive value is possible at $v_8,v_9$. In any positive pair, deleting
a nonzero coefficient of $v_6$ on one side or $v_5$ on the other strictly
increases the unnormalized dot product and decreases the corresponding
norm. Each apex has negative dot product with every opposite corner and
positive dot product with its own base. Thus it suffices to use directions
along $v_8+r v_3$ and $v_9+s v_1$ with $r,s\ge0$, including endpoint limits.

The dot products of corners $(8,3)$ with corners $(9,1)$ form the matrix
$\left(\begin{smallmatrix}c&c\\c&-c\end{smallmatrix}\right)$.
The normalized dot product is $c(1+A-B)/\sqrt D$, where $A=r+s$,
$B=rs$ and $D=(1+2cr+r^2)(1+2cs+s^2)$. Expand to get

$$
\begin{aligned}
2D-(1+c)(1+A-B)^2
&=(1-c)\big[(1-A)^2+B^2\big]\\
&\quad +(2c-2/5)B+(2+6c)AB\ \ge 0 .
\end{aligned}
$$

The maximum is $c\sqrt{2/(1+c)}=\sqrt{(5-\sqrt5)/10}$. Equality holds
at $(r,s)=(1,0)$ or $(0,1)$, pairing the projected midpoint of edge
$(8,3)$ with corner 9, or corner 8 with the projected midpoint of $(9,1)$.
These pairs also lie on the respective 13–14 and 5–19 seams. Hence the
minimum chord is

$$
d_* = R\sqrt{2-2\sqrt{(5-\sqrt5)/10}}\simeq 0.97392904 R .
$$

A path from 13 to 5 and back to 13 has length at least $2d_*$ even
if every visit uses a different point in its patch. Retracing a minimizing
chord attains this geometric bound. With the [ensemble radius floor](../ruler.json)
and [static flat optical calibration](../OPTICAL.md), the round trip takes
at least 3.068 periods of a stationary boundary clock at unit light speed.
A moving clock needs its own conversion to that time. The chart, the transfer
of this calibration and the interpretation of the records as a causal
round trip are separate hypotheses.
