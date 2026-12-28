# Which readings at home 8 fit the flight times at home 12?

Home 12 sends a tag, home 8 records its arrival and home 12 gets it back.
Each home counts incoming payments in its own credits. Can one constant
rate convert between those two counts?

**Four flights fit a constant rate if the delays can change.** With at
most one credit of error on each stamp, each leg's delay must then have
a range of at least $1861/2967$ of a home 12 credit. If both delays stay
fixed, the rate must vary by at least 580 parts per million (rounded).
Both limits are attainable. The readings alone cannot choose between them. A [separate level 0 test](#a-second-test-on-ordinary-records)
gives the precision needed to distinguish three proposed flight times.

**One more comparison can reject the constant rate.** In the arm of grant
4204 that waits at home 8, look up the intake on home 8's book. The only
compatible integers are **2,783,566 through 2,783,568**. This assumes the
same clock origins and rate survive the intervention. The published record
gives the wait length without the absolute intake.

## 2a · What the readers report

The [Universes record](https://github.com/muellerberndt/universes/blob/7223a1e0b1e14da16594d978346990bd50a38010/data/in-flight-reporters.json#L118-L215)
selects four trips retrospectively from 4,096 admissions on the bounded
level 202 continuing blank bank. A supplied passive tag follows the route
12, 25, 10, 3, 10, 23, 38, 21, 8, 3, 0, 5, 12 and brings the remote
stamp back. This is a calculation on the reported trips. It runs no repair
law and establishes no settlement of a whole level 202 sphere. The physical
calibration of these clocks remains open.

| Grant | Launch $T$ at 12 | Intake $U$ at 8 | Return $R$ at 12 |
| ---: | ---: | ---: | ---: |
| 605 | 3108571 | 2780391 | 3108572 |
| 1470 | 3110051 | 2781141 | 3110052 |
| 3146 | 3113016 | 2782638 | 3113017 |
| 3966 | 3114449 | 2783358 | 3114450 |

Allow each stamp to move by at most $e$ in its own units. Corrections can
be real and vary separately. These are deterministic tolerances. No
probability law or calibrated physical clock enters. A common shift of
either entire book only changes the free clock origin.

## 2b · Separating delay from rate

Let $F$ convert corrected home 8 readings to home 12 credits. Each
outward duration runs from corrected launch to converted intake. The
return duration includes any handling after intake. Both are nonnegative.
Limit the largest minus smallest duration on **each** leg to $D$,
with $0\le D\le1$. For the four one-credit trips, $D=1$ gives the same
existence test as unrestricted nonnegative delays.

Allow every secant slope of $F$ to lie in $[s,t]$, with $0<s\le t$.
The data fit exactly when a graph with these slopes can cross every box

$$
[U_i-e,U_i+e]\times[L_i,H_i],\qquad
L_i=T_i+1/2-e-D/2,\quad H_i=T_i+1/2+e+D/2.
$$

Indeed, shift the free origin so that the outward delays centre on
$1/2$ midway between their extremes. For unrestricted delays use the
launch and return bounds directly. Conversely, split each vertical
difference from $T_i+1/2$ into a common correction of both home 12 stamps
of size at most $e$ and a remainder of size at most $D/2$. Add the
remainder to $1/2$ for the outward leg and subtract it for the return.
This constructs both legs, even if the original stamp errors differed.

For each pair in order write $x=U_j-U_i$, $y=T_j-T_i$. Assume $x>2e$
and $y>2e+D$. The complete conditions are

$$
t\ge a=\max_{i<j}\frac{y-2e-D}{x+2e},\qquad
s\le b=\min_{i<j}\frac{y+2e+D}{x-2e}.
$$

To see sufficiency, put $r_i=U_i+e$ and use the smallest allowed graph
above all lower right corners,

$$
F(u)=\max_i\{L_i+\min(s(u-r_i),t(u-r_i))\}.
$$

The maximum preserves both secant bounds. The graph reaches at least
$L_i$ at each $r_i$. Evaluating at each left edge $U_j-e$ gives exactly
the pair tests for staying below $H_j$. Continuity gives a crossing.
Every feasible graph lies above this one, proving necessity too.

A constant rate $m$ needs $a\le m\le b$. With variable rates the least
ratio $t/s$ is $\max(1,a/b)$. For these four trips and $e=1$ it is

$$
\max\left(1,\frac{2245(1431-D)}{722(4447+D)}\right).
$$

Trips 1 to 3 bound $s$ and trips 3 to 4 bound $t$ up to the crossing
at $D=1861/2967$. The [explicit construction](test_flight_times.py)
uses strictly positive legs and linear interpolation between corrected
intakes. It permits a corner in the rate. Each leg separately gives the
same necessary limit by using either launch or return as anchor.

For a constant rate, comparing each lower bound with each upper bound
cancels the quadratic terms in $e$. The least tolerance is $19551/17690$
for fixed delays and $8292/8845$ for free delays. Thus even free delays
fail if the credit marks must be exact. Allowing a common one-credit
bin at each home also fails. Its midpoint gives $e=1/2$ after absorbing
the common offsets into the origin.

## A test with a witnessed wait

For free delays, allow different trip lengths. Each earlier intake
requires a common intercept $c$ for $F(u)=mu+c$ in

$$
[T_i-e-m(U_i+e),\ R_i+e-m(U_i-e)].
$$

Interval intersection at $e=1$ gives $4395/2219\le m\le4448/2245$
from the four trips. Given a later launch $T$, return $R$ and reported
home 8 wait $w$, both intake $U$ and departure $U+w$ must fit in order.
Cap the upper rate by $(R-T+2e)/(w-2e)$ if $w>2e$. This makes room for
the shortest corrected wait. Call the resulting rate endpoints $a,b$.
An empty interval excludes the trip. Otherwise the sharp bounds are

$$
\max_i\left(U_i-2e+\frac{T-R_i-2e}{b}\right)
\le U\le
\min_i\left(U_i+2e+\frac{R-T_i+2e}{a}\right)-w .
$$

At fixed rate, intersect the earlier intercept intervals with the later
one using intake for the lower intercept and departure for the upper.
Overlapping remote error intervals allow equal corrected stamps. Both
bounds on intake decrease with rate for a separated later launch.
Also require the next payment to advance the native intake count.
There are no gaps between the extremes because the constraints are
linear in $m,c,mU$ and division by positive $m$ is continuous.

* Omitting the fourth intake gives 2,783,358 through 2,783,366 from the
  first three trips. The published value is the lower endpoint. This is
  a retrospective check on selected data.
* At grant 4204 both supplied wait arms report 3,114,861 to 3,114,862 at
  home 12. Waiting one credit at home 8 gives the three values above.
  Waiting at home 3 gives four possible intakes at home 8, up to 2,783,569.
  Home 3's two credits have no calibration here. The same affine map
  admits all these alternatives with positive legs.
* A reported wait of four credits at home 8 would exclude the conversion
  if the launcher again records just one credit. Keep the route and
  reporting rules fixed and record both endpoints at each home. The
  waits use extra funding and signed copying. Without the return
  signature the tag fails to return by the cut. Keep that outcome
  separate from timed returns.

**Control across preparations.** Forcing [trial 820](https://github.com/muellerberndt/universes/blob/7223a1e0b1e14da16594d978346990bd50a38010/data/in-flight-reporters.json#L1-L12)
onto the same origins and rate lowers the upper bound to $1111/562$,
below $4395/2219$. That trial has a [different preparation](https://github.com/muellerberndt/universes/blob/374d4ea24598c1966f9acb1c16b522e5562636ea/data/timed-gate-returns.json#L167-L195).
This rejects pooling the raw books under those assumptions. Inferring
proper time or range requires an independent comparison that distinguishes
changes in handling and travel from changes in clock rate.

## A second test on ordinary records

**2a and 2b.** The [level 0 settlement](https://github.com/muellerberndt/universes/blob/7223a1e0b1e14da16594d978346990bd50a38010/data/in-flight-reporters.json#L216-L326)
uses seed 1541 and one release of 64,800 units at home 0. Its reported
archive digest is
`420def49ce0ebd9b1138fc3f58c1a0cb0aa4ed605896fef44028af4076aa3d23`.
Here the homes match payments without an installed pilot or a tag.
A reply means a later paid contact back. No particle identity follows.
These comparisons use their own books and **no** level 202 rate.

| Arm | Launches at 31 | Reply reaches 31 | Intakes at remote home | Remote reply |
| --- | --- | ---: | --- | ---: |
| 28 | 88, 91 | 95 | 88, 91 | 94 |
| 18 | 91, 93 | 94 | 114, 116 | 118 |

Can ordinary changes in flight duration explain what looks like a
changing clock? On either arm, divide all candidate elapsed durations
by the gap between launches. Let $p$ be the time from the second launch
to the return in those units. Let $r$ be the time between remote intakes
in the same units. At the remote home let $q$ be the handling time from
second intake to reply divided by its intake gap.

A positive first flight takes $f$. The second takes $f+r-1$ and the
return takes $p-(f+r-1)-rq$. All three can be positive exactly when

$$
0<r<\min\left(\frac{p}{q},\frac{1+p}{1+q}\right).
$$

Indeed, the second flight must lie strictly between $\max(0,r-1)$
and $p-rq$. This is an existence test for the displayed intervals
alone. Other entries in the full books can impose further restrictions.

* If the exact native counts advance at constant rates, arm 28 has
  $(p,q)=(4/3,1)$ and admits $r=1$. Arm 18 has $(p,q)=(1/2,1)$ and
  requires $r<1/2$. Its second flight would have to shorten by **more
  than half the launch gap**. Equal outward durations fail that test.
* Conversely, keep equal outward durations on arm 18. Then $r=1$,
  so $q<p$. Let $\rho$ at either home be the larger divided by the
  smaller elapsed duration per native credit on its two intervals.
  Since $p\le\rho_{31}/2$ and $q\ge1/\rho_{18}$, the product
  $\rho_{31}\rho_{18}$ must exceed two. These ratios concern the
  named intervals. The two launches bearing credit 91 on different
  arms are distinct events. Their order within a credit would need
  its own reading for a full calendar.

### How precise must an independent reader at home 18 be?

The record supplies three possible ranges for $q$ with the same
central and home 28 times. In increasing order these are the Euclidean
comparison, the terminal Gram comparison and equal flight times on
every contact. They are conditional inputs. None is a measured choice
between geometries.

With equal outward durations on an arm, the intake gap equals the
launch gap $P$ in elapsed units. Subtract $qP$ from the central time
$E$ between the second launch and the return. The result is the sum
of the second outward and return durations. The two need no symmetry.
For the supplied $P=225.906182$ and $E=37.616213$ on arm 18 the sums
are $[3.452734,3.452736]$, $[2.411480,2.411482]$ and $2$ respectively,
in the example's units. Neither central time comes from counting credits.

Read the two intakes and the reply on an independent clock. Allow an
error of at most $\epsilon$ times the true intake gap on each stamp,
with $0\le\epsilon<1/2$. The middle stamp enters the two differences
with opposite signs. Moving it against both endpoints gives the extreme
ratios $(q-2\epsilon)/(1+2\epsilon)$ and
$(q+2\epsilon)/(1-2\epsilon)$ when $q>2\epsilon$.
For adjacent alternatives with facing endpoints $l<h$, the error
ranges stay disjoint exactly up to the strict limit

$$
\epsilon < \frac{h-l}{2(2+l+h)} .
$$

The tight pair is terminal Gram and equal contact. A per-stamp error
of **one part in 2,541** of the intake gap suffices for all three.
One part in 2,540 permits overlap. This separates these three supplied
ranges under the stated errors. The missing measurement is an
independently calibrated interval ratio at home 18. Its two native
gaps of two credits each do not measure that ratio.

### Can home 18 use a counter without knowing its frequency?

Yes, provided it can check the stability of an independent counter.
Read its completed cycles at home 18's two intakes and at its reply
(credits 114, 116 and 118). Let $n$ and $b$ be the two successive
differences. The counter runs freely through all three readings. It needs
no synchronization, reset or absolute frequency. Assume the three
snapshots miss no cycles and leave the events unchanged.

Let $w$ be the ratio of cycles elapsed in the two intervals, second
over first, including fractions of a cycle. For a proposed $q$ band
and a bound on the ratio of mean frequencies, multiply their endpoints
to get the possible range $[l,h]$ of $w$. For $n\ge1$ the possible
integers $b$ are exactly

$$
\lfloor(n-1)l\rfloor\ \le b\le\ \lceil(n+1)h\rceil .
$$

Indeed, let $x,y$ be the unknown fractional cycles at the two intakes.
The reply count is $\lfloor y+w(n+y-x)\rfloor$. The expression inside
the floor fills the open interval from $(n-1)l$ to $1+(n+1)h$ by
continuity as $x,y$ range over $[0,1)$ and $w$ over its band. This
uses the same middle reading twice.

With equal mean frequencies the first separating count is **756**.
The three predicted reply counts are 114–115, 117–118 and 119–120 in
the order above. At 757 the last two alternatives can both give 119.
Every count from **1,245** separates them all. If the mean frequency
ratio may differ from one by 0.001, the corresponding first and
permanent thresholds are **890** and **1,513**. To verify the finite
[search](test_flight_times.py), take adjacent bands with facing
endpoints $l'<h'$. Once $(n-1)h'-(n+1)l'>2$, even the two integer
roundings leave a gap for every larger $n$.

The native books supply neither this counter nor its stability check.
At a symmetric fractional drift allowance of $411480/70820946$ (about
0.581%), terminal Gram and equal contact can give the same cycle ratio
even at unlimited resolution. This follows by equating their nearest
endpoints after multiplying by one plus and one minus the allowance.
An outcome outside every band challenges the three supplied calendars
or the reader assumptions.

### Why the direct payment cannot test marker order

The [direct link control](https://github.com/muellerberndt/universes/blob/7223a1e0b1e14da16594d978346990bd50a38010/data/in-flight-reporters.json#L393-L433)
reports 143,640 returns examined. Each direct delivery finishes within
the sender's turn. A direct payment that 31 sends before receiving the
reply must therefore reach 18 before 18 sends that reply. The two
directions cannot cross in transit. On reply 11, home 31 reads marker
7, a missing mark or the stale value 6 as the copy changes. A copied
ordinal checks the report. It gives no independent flight duration.

Both [proposed markers](https://github.com/muellerberndt/universes/blob/7223a1e0b1e14da16594d978346990bd50a38010/data/in-flight-reporters.json#L326-L392)
would need new launches between consecutive entries at home 31, the
send at 189 and the reply receipt at 190. On this service both must
arrive before home 18 sends its reply (entry 239), whatever the
geometry. The next recorded send at 31, entry 195, was already too late.

### What a separate route would need

For comparison, suppose two independent markers can travel while 18
sends the reply. Neither is in the recorded run. Assume they take the same
outward time as the prior payment and leave the reply unchanged, up to a
bounded combined error. Then the arrival of a marker launched after
delay $d$, relative to the reply, is $d-Pq$. Positive means after.
A separate repeat for each marker needs the same matched reply and
the same bounds in both repeats.

| Handling time $Pq$ in the supplied units | First marker | Second marker |
| --- | --- | --- |
| Euclidean, 34.163477 to 34.163479 | after | after |
| Terminal Gram, 35.204731 to 35.204733 | before | after |
| Equal contacts, 35.616213 | before | before |

One marker must fall in each open gap between bands. The two midpoints
**34.684105 and 35.410473** maximize the smaller clearance. The combined
error per comparison must stay strictly below **0.205740** to guarantee
this table. At equality the tighter gap allows a tie. The proposed delays
35 and 35.4 give 0.195267 with the rounded bands used here.

Home 31 could instead divide a reproducible **earlier** echo of length
$E$ into equal parts. On each grid the nearest tick to each midpoint
maximizes its clearance. The first grid with both gaps occupied has 33
parts. A finer grid can miss a gap again, as happens at 38 parts.
The first to beat 0.195267 has **51 parts**. Send at ticks 47 and
48 for clearance above 0.19876. These minima concern uniform grids with
zero at launch. They follow by [checking every tick through 51](test_flight_times.py).

This design needs a calibrated trigger at 31. One native credit between
send and reply supplies no such subdivisions. Include trigger error,
differences in travel and any shift in handling in the combined error.
If travel varies freely, the order cannot select a reconstruction.

## Replay

Run the [bound calculation](flight_times.py) offline. An optional path
to the raw JSON checks every extracted stamp and the archive SHA-256
`10dfa356228a3e957e7525ed32053e74d79fdeb7691e2ff4adf560003dc8fecb`.

```sh
python -m model.evaluation.universes.flight_times
python -m pytest -q model/evaluation/universes/test_flight_times.py
```
