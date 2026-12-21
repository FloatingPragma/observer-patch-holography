# Can two local clocks and a reunion select the curvature?

**The payment direction retains too much of its second angular
moment for an isotropic scalar diffusion in either round ball.**
This holds even after changing the radius assigned to each launch.
The two clocks below agree on a whole distribution of counts and
directions after one fixed conversion. The geometry test needs
neither conversion.

The laws are [Duet](../duet/SPEC.md) and its experimental
[Duet Shared control](README.md) on the twenty homes at Level 0.
The final law remains open. This test concerns a proposed motion
in [two spatial charts](../duet/README.md#where-curvature-enters).
Both charts allow the pair to carry an extra axis. The result
leaves motion coupled to that axis open.

[Releases](rim_trial.py) · [Reading](rim_read.py) ·
[Angular calculation](rim_field.py) · [Integer bounds](rim_bounds.py) ·
[Clocks](rim_time.py) · [Replay](rim_replay.py)

## 1 · Which question can be asked without a shared clock?

After a strict repair, two homes each hold one extra half.
Call their contact distance at launch $d$. For $d=1$ use
every release from the [two previous panels](FACE.md).
For a deeper launch, send one half one or two links away
from its partner along a shortest contact path. The path
and the retries are booked. After launch all offers are free.

One payment eventually reunites the halves. Its recipient reads
a doubled reserve of eight. Everyone can compare that address
with the two launch addresses. There is no need to decide which
of two disjoint payments happened first. No remote clock marks
are subtracted.

Use the same upper hands and energy analysers at the strict
repair as before. Each launch has one double and one vacancy
before repair, the reserve floor at every home and blank links.
On the new runs use the two previous edge mixtures equally often.
Choose the moving end uniformly, then choose uniformly among
neighbours increasing its distance from the fixed end. Every
unsuccessful booking is retained. The energy analysers, bookings,
release windows and publication of receipts are supplied.

## 2a · What the receivers predict

Calibrate unit bearings $n_i$ on the independent
[delivered pulse](../duet/openwave/row_04/pulse.py). Its contact
graph has a three-dimensional first nonconstant eigenspace.
In order of contact distance zero to five the cosines are

$$
1,\quad \sqrt5/3,\quad 1/3,\quad -1/3,\quad -\sqrt5/3,\quad -1 .
$$

Write $P=(n_i+n_j)/2$ at launch, $r=|P|$ and
$x=n_h\cdot P/r$ at reunion at $h$. Observer 13 receives
the address by publication of the two participants' report.
Each of the twenty homes gets the same answer in its own
choice of orthonormal frame. Keep the two means

$$
X=E[x],\qquad Y=E[(3x^2-1)/2].
$$

The first distinguishes forward from backward. The second
distinguishes an axis from its equator even if the two senses
of the axis are equally likely. The central placement has no
midpoint direction and is treated separately.

### A field from actual payment opportunities

For each of the 190 distinct pairs assign one unit of weight
to each direction in which either holder pays an empty home.
Give each payment to the other holder weight $z$. The rule
gives $z=\exp(-1/32)$ in Duet, $z=1$ in Duet Shared.
Indeed, write $p=\exp((\sqrt5-3)/32)$ for empty readiness and
$q=p\exp(-1/32)$ for holder readiness. A directed nonclosing
payment has probability $j=pq/600$ per proposal. A closing
one needs two holder answers, with a second admission factor
only in Duet. All loads are single, the face is stable and all
turns preserve the upper block.

Let $B$ have one column per receiving home, containing the
weights of the closing payments. Let $H$ be the Laplacian
of the nonclosing moves plus the row sums of $B$ on the
diagonal. For any reading $g$ assigned to the receiver,

$$
H u = B g,\qquad u(i,j)=E_{i,j}[g(h)].
$$

This follows by conditioning on the next offer and cancelling
the self loops. Each pair can reunite in at most five payments
with a uniformly positive probability, so absorption has finite
mean and the bounded solution is unique. This is a finite
harmonic extension from the receiving homes to the pairs.
It does not assume a continuous interior.

| $d$ | $r^2$ | Duet $X$ | Duet $Y$ | Shared $X$ | Shared $Y$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | .872678 | .476142 | .334325 | .483435 | .340469 |
| 2 | .666667 | .272993 | .124313 | .277174 | .126585 |
| 3 | .333333 | .144857 | .045397 | .147076 | .046228 |
| 4 | .127322 | .078128 | .016427 | .079325 | .016726 |

All orientations are evaluated separately. As a second check,
start with zero probability for each receiver. Add the direct
closing probabilities and propagate the previous lower bounds
over all nonclosing payments. After 640 payments the missing
probability is below $6\cdot 10^{-7}$ for every starting pair
on both laws. This includes rounding down at every step in units
of $10^{-9}$. The alternating series through terms eight and
nine brackets the Duet closing weight. Assign the missing
probability the most adverse possible angular answer.
[The integer check](rim_bounds.py) also encloses the bearing
cosines using integer square roots and rounds both moments
outwards.

### What the clocks add

Each holder counts two kinds of local ready answers while its
doubled reserve is seven. Count a load question only at the end
designated by its recorded binary setting. Count a face question
only at its designated payee. Include the answer even if another
participant waits. Add those counts from the two holder histories
to obtain $L$ and $F$. Each mark has one owner. The booked
payments add neither kind of mark.

Until reunion each proposal has three disjoint possibilities
of interest. A load mark has probability $.065q$, a face mark
$.025q$ and a payment the rate above. Each holder belongs
to three edges out of thirty and three faces out of twelve.
The chance of designation is one half or one fifth respectively.
A mark leaves the placement and all future readiness rates
unchanged. Thus, given the combined count and the payment path,
the load count is binomial with success probability $13/18$.
This statement also holds given the combined count and the
receiver alone. It uses no global time as an input to a reading.

An observer with only the load counts can predict a different
clock. Retain each load mark independently with probability
$5/13$. Conditional on a combined total of $m$, the retained
count has the same binomial law with parameters $m,5/18$ as
the actual face count. This gives the entire joint law with
the receiving address. It makes no claim that the two counts
coincide on a particular trial. The [prediction](rim_thin.py)
averages binomial probabilities directly.

For either count $N$ take $c=39$ for load or $15$ for
face. For $0\le t\le c/p$ conditioning on one offer gives

$$
E[(1-tp/c)^N g(h)] = (H+t I)^{-1} B g,\qquad
\frac{p}{c} E[N] = H^{-1}\mathbf 1 .
$$

Indeed the mark probability divided by $j$ is $c/p$.
Discounting the continuation at a mark therefore adds $t$
to the diagonal. Differentiating at zero gives the second
identity. This comparison checks time and direction together.
It establishes a conversion on this preparation. A common
proper time would need a further comparison with an independent
instrument.

The scaled means at successive depths have increments
$4/3,5/6,1/3,1/6$ for **both** laws. Sum $Hu=\mathbf1$
over the shells inside each cut. The numbers of pairs inside
are 160, 100, 40 and 10. The numbers of crossing links are
120, 120, 120 and 60. Each ratio is the difference of the
means across the cut. For the entire set of 190 pairs there
are 60 closing directions of weight $z$, giving the first
mean $19/(6z)$. The radial differences cancel this cost.

## 2b · Testing both round charts

Test an isotropically diffusing scalar from the stated midpoint
to its first hit of the rim. Use the same angular readout at
both ends. A radial change of clock speed multiplies the
generator and leaves harmonic functions unchanged. For curvature
$K$ the radial factor of angular degree $l$ satisfies

$$
(1-Kr^2) f''+(2/r-3Kr)f' - l(l+1)f/r^2=0.
$$

This is the Laplacian of $dr^2/(1-Kr^2)+r^2d\Omega^2$
on that angular component. Substituting $r^l v(Kr^2)$ gives
the regular solution

$$
r^l\,{}_2F_1(l/2,1+l/2;3/2+l;Kr^2)
$$

divided by its value at one. Use the first two degrees for
$X,Y$. At $K=1$ the first is also
$2(\arcsin r-r\sqrt{1-r^2})/(\pi r^2)$.
For the raw and centred charts respectively the first moments
at separation two are .71019 and .46210. At separation three
they are .45472 and .27516. The same predictions apply to both
laws under this interpretation.

A fixed positive gain on the first angular moment cancels in
the ratio to separation one. The unit chart has the smaller
ratio at either deeper launch. This also follows from the
positive series above. Increasing $K$ from zero to one gives
relatively more weight to larger powers, which decrease faster
on moving inwards.

For a separate time check assume constant diffusivity. Put
$v=\arcsin(\sqrt K r)$ and $w(r)=(1-v\cot v)/(2K)$.
The radial Laplacian of $w$ is one. The mean count to the
rim is proportional to $w(1)-w(r)$. With any common added
delay and any positive conversion, the ratio of the second
inward increment to the first must therefore be 1.24312 or
.90704, respectively. The payment prediction is .625.
A varying speed can change these times.

### Could a different radius or curvature restore the angular fit?

Consider any regular spherical ball in proper radial coordinate
$s$ with metric $ds^2+a(s)^2d\Omega^2$. Take $a(0)=0$,
$a'(0)=1$ and $a>0$ away from the centre. Allow positive
radial conductivity $k$, regular and nonzero at the centre.
Assume $ak$ is nondecreasing. Constant conductivity and
nondecreasing sphere areas suffice. The generator is a positive
multiple of $\operatorname{div}(k\nabla)$. Treat the observed
launch radius as fixed for each separation. No radial scale
from the chart enters the following bound.

For an outer sphere, let $f_l$ be the regular harmonic
continuation of degree $l$ with unit boundary factor.
In the coordinate $dv=ds/a$, the radial equation becomes

$$
\ddot f_l+b\dot f_l=l(l+1)f_l,\qquad
b=\frac{d\log(ak)}{dv}\ge0 .
$$

The regular positive solution grows outwards. In fact
$(a^2 k f_l')'=l(l+1)k f_l$ with primes in $s$, and
the regular solution starts proportional to $s^l$.
For $y=\dot f_1/f_1$ this gives
$\dot y=2-y^2-by$. Starting at the central limit one,
$y$ cannot cross above $\sqrt2$. Put $\alpha=\sqrt3$.
Then

$$
\left(\partial_v^2+b\partial_v-6\right) f_1^\alpha
=f_1^\alpha[2\alpha-6+\alpha(\alpha-1)y^2]\le0 .
$$

At the centre both functions vanish and on the outer sphere
both are one. A positive interior maximum of
$f_2-f_1^\alpha$ would contradict this inequality. Hence

$$
Y\le X^{\sqrt3}.
$$

Apply this first with the rim as boundary. At separation one
both payment laws violate the bound. There is also a test
allowing different unknown positive gains for the two angular
moments, constant across launches. Normalize each continuation
at the sphere of separation one and evaluate at separation
three. Regularity makes the normalized solution the same one
as if the outer sphere had been the boundary. All fixed gains
cancel. On both laws the exact bounds give

$$
X_3/X_1 < .305,\qquad Y_3/Y_1 > .135,\qquad
.305^{19}<.135^{11},\quad 19/11<\sqrt3 .
$$

Thus these two depths already exclude this whole class of
scalar interpretations, even with those gains. The comparison
between one and two alone does **not** give this exclusion.
A distribution of starting radii, a detector that mixes angular
modes, internal orientation or different transport may evade the
argument. The statement concerns the given bearing calibration
and the finite predictions. It places no general exclusion on a
three-dimensional effective field.

### What is lost in describing the pair by a point?

Project the receiver direction onto each of the twenty home
directions. Include the second polynomial of every projection.
[Comparing all pairs](rim_field.py) gives 75 ties between
different launches at first order alone, to tolerance
$10^{-12}$. With both orders, any two of the 190 responses
differ on at least one projection by over .004 on both laws.
Even the ten opposite launches with midpoint zero retain
distinct second moments. This distinguishes their distributions,
not individual launches from one receipt. A walk on pairs of
surface addresses predicts every one of these readings.

Here is a test with no assumption about angular blur. Compare
$(0,8)$ with $(2,7)$. Both separations are three. All four
cross distances are two. The bearing table gives

$$
|n_0+n_8-n_2-n_7|^2=4-4/3-8/3=0 .
$$

Thus both preparations have exactly the same midpoint. They
even have the same joint distribution of the radial payment
history and both clock counts. From separations one through
five the numbers of neighbours decreasing, preserving or
increasing separation at either holder are respectively
$(1,0,2),(1,1,1),(1,1,1),(2,0,1),(3,0,0)$. Only the last
move to reunion has the closing weight. Mark probabilities
are constant. The same transition and clock rules on these
five separations therefore apply from either start.

Yet **observer 9** receives the final payment with different
probabilities.

| Law | $(0,8)$ | $(2,7)$ |
| --- | ---: | ---: |
| Duet | .045811 | .043798 |
| Duet Shared | .045735 | .043686 |

The [integer check](test_rim.py) bounds each difference
above .002 even after charging all missing probability
against it. No detector taking only that point and the two
count histories as input can explain this distinction.
Preparation memory or an internal axis could do so.

This is a finite prediction with limited power for direct
verification. Let $p_h,q_h$ be the two receiver laws and
$A=\sum_h\sqrt{p_h q_h}$. Rounding down again gives
$A>.9999$ in each law. The affinity on $n$ repetitions is
$A^n$. Applying Cauchy–Schwarz to the difference and sum
of the square roots bounds total variation by
$\sqrt{1-A^{2n}}$. Even 1,536 independent addresses from
one unknown fixed member of this pair give less than .76
optimal accuracy with equal prior odds. The actual launches
cover many pairs. We claim no direct resolution of this
small difference in the archive.

### A control for the choice of angular moment

The fourth polynomial $(35x^4-30x^2+3)/8$ has mean
above .15 at separation one and below −.01 at separation
two in both laws. The same integer enclosure proves the signs.
For isotropic angular diffusion for a fixed duration $T$,
the angular Laplacian gives the fourth mode eigenvalue −20.
In units absorbing the angular diffusivity, a point launch
has fourth moment $\exp(-20T)$ relative to its direction.
Mixing over nonnegative durations independently of the angular
noise preserves nonnegativity. A constant detector gain for
this mode can change the sign only at both depths together.
The twenty addresses may mix angular modes. The comparison
at the same midpoint above avoids the gain assumption.

## What the archive can resolve

The adjacent runs are retrospective. At each law use 1,024
from the ring and 2,048 from the face panel. Errors in these
tables are standard errors over complete independent releases.

| Law | First moment | Second moment | Fourth moment |
| --- | ---: | ---: | ---: |
| Duet | .48374 ± .01037 | .34594 ± .00930 | .16857 ± .00634 |
| Duet Shared | .50377 ± .01018 | .35781 ± .00924 | .17162 ± .00638 |

For the direct bound $Y\le X^\alpha$ allow any common
first moment $m$ in $[0,1]$ within each panel. Write

$$
W_m=(3x^2-1)/2-\alpha m^{\alpha-1}x+(\alpha-1)m^\alpha .
$$

At the true $m$, the null gives $E[W_m]\le0$.
The nonnegative product of $1+.08W_m$ over independent
replicas has expectation at most one. Divide the possible
means into 1,000 equal intervals. On each, minimize each
factor separately by clamping $x$ to the interval. Use
the smallest resulting product. Its logarithm is at least
12.58 on Duet and 10.54 on Duet Shared. Both exceed
$\log 40$, the bound at .025 per law under this test.
This tests the unblurred interpretation. The two-depth
calculation allowing gains is a separate law prediction.

With the same adjacent runs, Duet has 409,596 load and
157,074 face marks. Duet Shared has 371,951 and 143,691.
The conditional binomial tests give .322 and .155.
With $t=.2$ the respective discounted first moments are
.44164 and .44189 on Duet against .43514 predicted.
Duet Shared gives .46153 and .46112 against .44241.
Both clocks are read on the same releases.

### Does this work with the usual hands and a different end event?

Return to the [signed-probe trials](JUNCTION.md). Use every
free question at 6 through its first movement or face release.
The [control](rim_control.py) uses the default-hand panel with
manifest SHA-256
`964bc076d5103519731d503e4d647473b5097847ebc6d14b4364158a13d14123`.
Here count all of 6's ready marks, with no designation.
The incident question probabilities .065, .0625 and .01
for load, face and reserve have ratio $26:25:4$.
At each offer they multiply the same current readiness at 6,
even with changing hands. Each possible terminal event needs
a ready answer there, so there is always a first mark.
Summing over histories before that mark preserves the ratio.

| First mark at 6 | Load | Face | Reserve | Trials with only one mark |
| --- | ---: | ---: | ---: | ---: |
| Duet | 2,368 | 2,355 | 397 | 597 |
| Duet Shared | 2,440 | 2,299 | 381 | 613 |

The smallest of six two-sided first-mark binomial test
probabilities is .145. Now condition on **one mark in total**.
In both panels, zero of those marks are reserve questions.
A reserve question cannot be the stopping event.
Independent assignment at the first-mark proportions given
the total would give probabilities below $3\cdot10^{-20}$
for zero in either panel. These windows change the question
and the stopping rule as well as the apparatus. This checks
the need for a stop that does not select the clock label.
It does not isolate a hand effect.
