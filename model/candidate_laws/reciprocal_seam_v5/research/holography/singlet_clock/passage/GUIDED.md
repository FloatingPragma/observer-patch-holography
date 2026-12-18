# Sending the clock by a controlled sequence

**2a · The receiving station recovers 28 out of 28 dates.**
The transfer uses prescribed exchanges, local neutral questions
and an electric phase adjustment by waiting. It tests a
controlled instrument. The [free comparison](ARRIVAL.md) uses
the same path with all three controls removed.

[Plan](PLAN.md) · [Scoring rule](SCORING.md) · [Records](replies.json)
· [Reader](reader.py) · [Tests](test_passage.py)

## What is fixed by the opening journals?

Use the [named stations and run](README.md#who-compares-which-records)
and the [49-home extract](route.py). Among 4,220 oriented
simple paths of 18 homes, 298 use four sets at each station.
Four of these give identical sets by relative contact. Take
the first in lexicographic order. Only enrolled contacts,
priority and names enter this selection. The matching times
of the eight contacts at either station, numbered from zero,
are 0,1,2,1,0,1,2,3.

**Withholding one receiver.** Use the [seven journals](../../receivers/README.md)
and their mutual calibration. Remove one column on all 14
origins of this path outside that calibration. Repeat for
each column. A predictor receives only the six other entries,
the ranges between receivers, the enrolled walks and the
withheld receiver's calibration on other origins. The
[first-delivery rule](../../../../openwave/world/RULER.md)
makes first counts shortest enrolled walk lengths.

For a visible count $t$ and exact mutual range $d$,
$|t-d|$ and $t+d$ bound the missing count. If another
calibration origin at count $u$ has a known walk of length
$k$ to the target, use $u-k$ and $u+k$. Take the strongest
bounds. At an origin whose complete neighbourhood is known,
the lower bound is also at least one plus the least neighbour
lower bound. The upper predictions agree with all 98 counts.
The bounds meet in 95 cases. For receiver 1106 at 1109 and
1165 the brackets are [6,8]. For receiver 1565594275 at
1109 the bracket is [3722,3724]. The higher endpoint is
observed in each. These comparisons concern counts. They
leave the three unresolved alternatives in the inference
and make no prediction of supplier slots.

**Where the guide turns.** Use the [World reconstruction](../../../../openwave/world/lens_archive.py)
after scoring the counts. Every consecutive separation is
one in the largest-coordinate distance of each published
four-coordinate lift. The ten sums of positions of nine
consecutive occupied seats span four affine dimensions
in both lifts. Dividing by nine gives the centres of the
ten blocks. A common rank-three linear display takes their
differences onto a three-dimensional space. Each of the 28
receiver displays passes the direct test. The route from
seat 8 to 17 alone passes the same rank checks. These are
properties of the display and a specified test of occupancy.
They give no proper lengths or angles.

**A larger class of charts.** Use the signed recovery rule
of the [receiver construction](../../receivers/glue.py)
on the named local origins and mutual near counts. The
largest component of origin minus receiver attains the
distance for a near receiver. Reverse this sign for a distant
receiver. Also require distance one from 796 to both 790 and
785, using the enrolled contacts. These two extra comparisons
extend the seven-column rule. The published charts pass them.

Translate 1118 to zero. Call 1106,1119,1113 respectively
$X,Y,Z$ and 790,796,785 respectively $P,Q,R$.
Distant home 1565594273 has a component $D=3728$ by its
reading of the centre. Its readings $D-1$ of $X,Y,Z$ force
all three to have 1 there. All their components are in
$[-1,1]$. At 1114 the centre count is 3 and the $X$ count
is 4. In a second component 1114 therefore has 3, $X$
has −1, and $Y,Z$ have 1 by their counts of two. Use $Q$
in the same way with $Y$ to fix a third component. Only the
remaining component permits $Z$ to see $X,Y$ at two. Thus

    X = (1,−1, 1, 1)    Y = (1, 1,−1, 1)    Z = (1, 1, 1,−1).

The counts of $P,Q,R$ at the centre and $X,Y,Z$ are
respectively (2,3,3,1), (3,2,4,2) and (2,1,3,3).
Thus $P=(u,2,2,b)$, $Q=(w,r,3,s)$ and $R=(v,a,2,2)$
with $a,b$ in $[-2,0]$ and $r,s$ in $[-1,1]$. The two
extra distances force $r=s=1$ and $a=b=0$. The last three
components of the distant receiver are at most $D-2$ by its
readings of $X,Y,Z$. Only the first can attain the counts
$D,D+1,D$ of $P,Q,R$. Hence $u=v=0$, $w=-1$. The rows
$P,Q,R,X$ have determinant −8. This proves full span for
the route including these five points under every such
chart. On a successful guided crossing the centre moves
by one ninth of the traversed edge. Every edge occurs,
so the full sequence of centres has this span as well.
Arbitrary nonlinear reconstructions are outside the claim.

## What the controls do

[Collider calculation and independent product](transfer.py)
· [Sampling](experiment.py)

After preparation and a hidden sender delay, serve seats 9
and 10 together 7,963 times. Both are neutral. Then move
the occupied block by one seat nine times. In each shift
pass one neutral to the left across the block. Serve each
such contact twice, then ask if its left seat is neutral.
Stop at the first no. Keep the electric prices of all 17
links throughout. The controller supplies the order.
The neutral test preserves alternatives with different
negative layouts.

Let $E_0=o$, $E_9=o-3$, with $E_i$ the field after $i$
charged ranks, $D_i=E_i^2/108$ and $g=\pi/4$. For a given
layout, two exchanges with a neutral at rank $i$ contribute
the move amplitude

$$
 \frac{g\sin(2w_i)}{w_i}\exp[-i(D_i+D_{i+1})],
 \qquad w_i^2=g^2+(D_i-D_{i+1})^2/4.
$$

This follows by exponentiating the two-level exchange twice.
Both paths, stay then move and move then stay, contribute.
The common factor $i\exp(-2ig)$ equals one. A success keeps
the order of the charged names. In shift $j$ starting at
zero, the sixteen spectators at each crossing include
one copy of each internal field, $j$ left and $8-j$ right
boundary fields. Nine crossings pay 18 copies of each
internal price. The active links add two more copies of
each and one of each boundary. Summing nine shifts gives
180 internal and 657 of each boundary price. Waiting $W$
adds $W$ internal and $9W$ right boundary prices.

The phase difference between layouts therefore depends
on $(W+180)/108$ times an integer. The chosen wait puts
this coefficient close to $24\pi$. It was chosen using
pilot calculations. Removing it keeps the same arrival
rates and reduces the surviving weight in the original
two lines to less than .4. With the wait, the missing
weight is below .00163 on the tested inputs. The
[preparation error account](../PREPARE.md) with the smaller
final norms gives a pointwise allowance of .05 for the
two-line approximation at all subsequent lists.

**Other inputs.** Let the positive magnitudes of the diagonal
map lie between $a$ and $b$, and let $\delta$ be the arc
covered by its phases. Rotate the midpoint to zero.
The real part of the mean amplitude is at least
$\cos(\delta/2)$ times its mean magnitude. For magnitude
$x$, use $x^2\le(a+b)x-ab$ and minimize over its mean.
The squared overlap after normalization is at least
$4ab\cos^2(\delta/2)/(a+b)^2$, even with a reference.
This gives .921 at offset zero and .959 at one. The
success probability is at least $a^2$, respectively
above .305 and .436. These bounds describe the accepted
operation. They exclude preparation losses.

## Which records carry the date?

On the four tested launches, after the hidden delay of
0 to 6 sender lists, transfer succeeds with probability
.892 to .928 given preparation. From a sharp start the
combined probability ranges from 2.69 to 27.17 per million.
The file records the surviving preparation probabilities
in units of $10^{-11}$, and the 81 stop probabilities and
arrival given preparation in units of $10^{-10}$. Terminal
rates use $2^{20}$ retained copies per question, the longer
curves $2^{16}$. The [sampler](../after.py) rounds total
success to eleven decimal places and terminal rates to seven.

Compare the early two-home counts with the announced sender
runs. The largest discrepancy at the correct delay is
.01732. Every wrong delay misses by at least .07498 on
one early question. Each batch gives exactly one date.
All 28 trials with the negative layout copied during
flight give no date. At delays 29, 101 and 1,000,003 the
other seven homes give 588 comparisons. The largest
discrepancy is below .00976. Substituting any wrong delay
misses at least one of the 21 questions by more than .04384.

Use $\sqrt{\log(16384/.01)/(2N)}+10^{-6}$ per measured
rate for 99% simultaneous sampling coverage. This covers
the 7,288 questions including calibration, controls and
long windows. The point fits on the sixteen curves differ
from the isolated frequencies by less than .00008 radians
per list. With the .05 allowance, individual weak curves
can leave the entire frequency interval open. Intersecting
the [frequency intervals](../after.py) at a common setting
confines the common angle to within .008 of the corresponding
isolated value. This uses a shared frequency hypothesis.
