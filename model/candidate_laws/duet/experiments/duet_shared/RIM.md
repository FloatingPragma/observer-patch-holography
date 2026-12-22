# Can two local clocks and a reunion select the curvature?

**The payment direction retains too much of its second angular
moment for an isotropic scalar diffusion in either round ball.**
This holds even after changing the radius assigned to each launch.
The two clocks below agree on a whole distribution of counts and
directions after one fixed conversion. The geometry test needs
neither conversion.

The laws are [Duet](../../SPEC.md) and its experimental
[Duet Shared control](README.md) on the twenty homes at Level 0.
The final law remains open. This test concerns a proposed motion
in [two spatial charts](../../README.md#where-curvature-enters).
Both charts allow the pair to carry an extra axis. The result
leaves motion coupled to that axis open.

[Releases](rim_trial.py) · [Reading](rim_read.py) ·
[Angular calculation](rim_field.py) · [Integer bounds](rim_bounds.py) ·
[Clocks](rim_time.py) · [Replay](rim_replay.py)

**With the usual instruments and no booked contacts**, the
mean alignment at the first reunion is below .624 in Duet and
.629 in Duet Shared for every adjacent source. Both round
charts require more than .636 for this scalar transport and
bearing calibration. [The free comparison](#removing-the-bookings)
uses the native cancellation bound from Duet.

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
[delivered pulse](../../openwave/row_04/pulse.py). Its contact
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

## Removing the bookings

The [first receipt calculation](../../openwave/FIRST_LIGHT.md)
starts with a double and vacancy on adjacent homes. Keep the
same prices of three, otherwise single loads and blank edges.
Use **every** lottery offer, including those before cancellation.
Let the participants read the source pair at strict repair and
the receiver at the first reunion. No departure deadline, phase
tag or successful path is selected. [The bound](rim_native.py)
uses the rate enclosures and contact symmetries from that
calculation. [The releases](rim_release.py) use the default
opening hands everywhere.

### 1 · What is independent of the hands?

At the reserve floor the signs cannot move into the singles.
No reserve can move either. Only the mutual load comparison
can repair the pair. It has a uniformly positive chance at
each offer, so cancellation occurs almost surely. It leaves
two extra halves on the source pair, one written edge, all
loads single and all faces stable. Thereafter the only
changes of position are payments. The same positive lower
bound argument as before gives eventual reunion.

Duet's usual receiving measurement of the two singles
leaves product hands. Subsequent quiet turns and filters
are local. For each home write $s_i$ for its current mean
of $\exp((g-\gamma)/16)$ over the hand scores, where
$\gamma=(3+\sqrt5)/2$. Thus
$\exp(-\gamma/16)\le s_i\le1$. Condition on the past, before
drawing the next address. The same factor applies whichever
neighbour is chosen. In units of $1/600$ per offer the rate
of a directed payment $i\to j$ is

$$
p q\, s_i s_j
\begin{cases}
\exp(-1/32) & \text{closing in Duet},\\
1 & \text{otherwise}.
\end{cases}
$$

For the shared draw, one holder and two holders have the
same joint admission rate. This calculation applies at
distinct placements through the closing move. It allows
the factors to depend on the complete past and to change
even when the placement is unchanged.

### 2a · A bound uniform over those factors

Put $V(h)$ equal to an upper enclosure of the observed
cosine at each possible receiver. Seek one number $V(x)$
per distinct placement satisfying

$$
\sum_{i\to j} a_{ij}(x) [V(x_{ij})-V(x)]\le0,
$$

where $x_{ij}$ is the next placement or the terminal address.
Sum this drift inequality to reunion or a finite cut.
Boundedness and almost sure reunion then give $X\le V(x_0)$
at the source pair $x_0$. Reverse both inequalities for a
lower bound.

For fixed $V$ the expression is affine separately in each
$s_i$. At most eight homes appear, so testing at most 256
corners per placement covers every history. The calculation
uses a sparse solve to **propose** $V$, then checks all 190
placements at every corner using integers. It rounds $V$ in
units of $10^{-9}$ and takes the adverse end of each directed
rate interval in units of $10^{-10}$. Relabelling the contact
graph maps every oriented source edge to 0–1. No symmetry of
the port phases or of the prepared hands is needed for the
corner bound.

| Bounds used | Upper bound on $X$ |
| --- | ---: |
| Allow unrelated rate factors on each direction in Duet | .712458 |
| One factor per home in Duet | .623440 |
| One factor per home in Duet Shared | .628493 |

This distinction matters. The first bound alone would
leave the centred chart open. Even for a fixed choice of
angular calibration the corners need not be attainable.

For the upper opening $e_4$ of the first receipt experiment,
Duet's two phase-4 answers have joint probability at least
.87. On that branch all hands stay upper. Otherwise only
the source homes may leave the upper block. Use the adverse
directed rates separately on each branch and combine the
nested bounds with weights .87 and .13. This gives

$$
.46271<X<.48278,\qquad .32246<Y<.34075 .
$$

Thus even with the native detector this opening violates
$Y\le X^{\sqrt3}$. The stronger two-moment statement here
requires the specified upper opening. The uniform first
moment bound above also covers the usual opening.

### 2b · The comparison with a round ball

At the adjacent midpoint, $r^2=(3+\sqrt5)/6$ and
$r\sqrt{1-r^2}=1/3$. The smallest normalized first
moment on $0\le K\le1$ occurs at one. Use the closed
form above with $\arcsin r=\pi/2-\arctan w$ and
$w=\sqrt{1-r^2}/r<.382$. Substituting
$\arctan w\le w-w^3/3+w^5/5$, $\pi>3.14$ and
$r^2<.87268$ gives $X>.636$. The gap is a prediction
for an observer comparing **receiver addresses**, with
no clock convention. A different bearing detector or
transport with an internal direction remains possible.

### Free launches with the default opening

Use ten independent trials in each sense of all thirty
source edges for each law. The [reader](rim_free_read.py)
checks the signed preparation, all waits and answers, the
strict cancellation and the closing receipt. In 1,200 runs
the laws made 2,967,239 comparisons. The cap of 150,000 per
release would abort the run. No trial reached it.

| Law | Releases | $X$ and standard error | Upper end of interval |
| --- | ---: | ---: | ---: |
| Duet | 600 | .45542 ± .02392 | .57628 |
| Duet Shared | 600 | .47622 ± .02407 | .59708 |

Use the two-sided Hoeffding radius
$\sqrt{2\log(2/.025)/600}=.12086$ separately on each law.
Both intervals miss .636. The test concerns the mean over
the two senses of all edges. The integer calculation above
applies to each edge separately. The samples alone would
not resolve a gap as small as .636 minus .629.

### Does the clock comparison survive changing hands?

After reading these bearings we tested the clocks on the
same releases. There is a distinction between the agreement
of averages and the full distributional forecast above.

At any offer let $r_i$ be the current probability of a ready
answer at holder $i$ if asked. Before drawing the next
address, the probabilities of a designated load and face
mark at this home are $.65(3/30)r_i/2$ and $.25(3/12)r_i/5$.
They have ratio $13:5$ whatever the hand. Before cancellation
both probabilities vanish because there are no holders.
There is at most one designated mark in a question. Thus
$D=L-13F/5$ has conditional mean increment zero. The
conditional second moment of its increment is $13/5$ times
the probability of a mark. At first reunion this gives

$$
E[D]=0,\qquad E[D^2]=(13/5) E[L+F].
$$

For a finite cut, sum the conditional identities. Cross
terms vanish. The positive chance of closing in boundedly
many offers gives a geometric tail on each law, so the first
two moments pass to the limit. The calculation works even
when a ready answer changes later rates. It does not justify
conditioning on the final total when those rates can change.

For a proposed load fraction $a$ on every mark, use

$$
R(a)=\frac{\int_0^1 u^L(1-u)^F\,du}{a^L(1-a)^F}.
$$

With $u$ fixed the next multiplier is one without a mark,
$u/a$ on load and $(1-u)/(1-a)$ on face. Its conditional
mean is one. Mixing preserves this property, and stopping
leaves expectation at most one by nonnegativity. Accumulate
counts across releases for each law separately. Test $13/18$
and the control $1/2$ at .05/4 by comparing $\log R$ to
$\log 80$. This is an additional check chosen after the
angular experiment.

| Law | $L,F$ | Mean $D$ | Mean $D^2-2.6(L+F)$ | $\log R(13/18)$ | $\log R(1/2)$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| Duet | 90,538 and 34,502 | 1.39 ± .90 | −52.32 ± 41.61 | −4.69 | 13,008.56 |
| Duet Shared | 76,776 and 29,411 | .51 ± .97 | 101.23 ± 69.89 | −5.50 | 10,939.54 |

Only equal designation rates fail this check. Standard errors
in the two middle columns describe variation across entire runs.
Neither counter supplies an independent time unit. For instance,
changing the offer mixture would change the ratio while leaving
the same operator for each ready answer.

## Which predictions survived the deeper launches?

Use all 6,144 additional launches. After booking, the laws
made 19,242,443 comparisons up to the first reunion. The
readings below omit the simulator's proposal counts. Observer
13 compares only the launch and closing reports and the
holders' two totals. We fixed the two angular moments, contact
prediction, two round predictions and dipole contrasts locally
before collection. We added the other checks while collecting
the deeper launches, before reading their outcomes. These
are separate comparisons. The plans have no external timestamp.

### 2a · Where will the payment arrive?

| Law and $d$ | Releases | $X$ | $Y$ | Two error bounds |
| --- | ---: | ---: | ---: | ---: |
| Duet 2 | 3,072 | .26901 ± .01055 | .12079 ± .00838 | .06621 and .04966 |
| Duet 3 | 1,536 | .13171 ± .01500 | .04416 ± .01174 | .09364 and .07023 |
| Duet Shared 2 | 1,536 | .25476 ± .01497 | .11350 ± .01165 | .09364 and .07023 |

The last column uses the ranges 2 and 1.5 times
$\sqrt{\log(2/\delta)/(2n)}$ with $\delta=.05/21$.
The 21 comparisons are the two moments in three groups
under three predictions, plus three one-sided contrasts.
The displayed ± values use one standard error over releases.
They describe sampling spread and do not set the decision.

All six predictions from the contacts fall within the bounds.
The raw chart misses all six. The centred chart misses five.
Its second moment at three is .08311, still compatible with
the sample. At two the two charts predict .51220 and .23010
for $Y$, and at three the raw chart predicts .21214.

### 2b · Could one change the calibration?

Let $t$ be the centred ratio $X_d/X_1$ predicted at each
depth. Under either chart with constant positive gain the
mean contrast $X_d-tX_1$ must be nonnegative. Use the
one-sided bound $\sqrt{2(1/n_d+t^2/n_1)\log(1/\delta)}$.
The first and third rows reject that prediction. The
middle row leaves it open under this bound.

| Law and $d$ | $t$ | Contrast | Bound | Additional log product |
| --- | ---: | ---: | ---: | ---: |
| Duet 2 | .72593 | −.08215 ± .01295 | .07750 | 18.81 |
| Duet 3 | .43226 | −.07739 ± .01566 | .09274 | 11.65 |
| Duet Shared 2 | .72593 | −.11094 ± .01670 | .09969 | 21.67 |

The last column is a separate test. Pair each deeper launch
with the next one or two adjacent launches in manifest order,
ring first. Let $w$ be $t$ times their average cosine minus
the deeper cosine. Average the five products of $1+\lambda w$
over these disjoint groups for $\lambda=.05,.10,.15,.20,.25$.
The factors are positive. Independence and the arithmetic
mean bound on a geometric mean give expected product at most
one under the contrast hypothesis, even if individual means
vary across the preparation. All three log values exceed
$\log 60$ at .05/3.

The further fourth moment test is **unresolved** in these
samples. At two we read −.00826 ± .00524 on Duet and
−.02180 ± .00734 on Duet Shared. Multiply $1+.15 P_4(x)$
on adjacent runs and $1-.15 P_4(x)$ at two. A fixed gain on
isotropic angular diffusion requires that at least one of the
two products have expectation at most one. The smaller logs
are .90 and 3.59. Neither clears $\log 40$ at .025 per law.
This illustrates the distinction between the signs proved
for the finite law and the precision of the observed counts.

### 2a · Testing the clocks on the same releases

| Law and $d$ | Mean $L$ | Mean $F$ | Predicted means | Binomial probability |
| --- | ---: | ---: | ---: | ---: |
| Duet 1 | 133.33 ± 3.46 | 51.13 ± 1.33 | 130.50 and 50.19 | .322 |
| Duet 2 | 183.69 ± 3.62 | 70.65 ± 1.40 | 183.76 and 70.68 | .999 |
| Duet 3 | 220.09 ± 5.30 | 84.67 ± 2.06 | 217.04 and 83.48 | .934 |
| Duet Shared 1 | 121.08 ± 3.26 | 46.77 ± 1.26 | 126.48 and 48.65 | .155 |
| Duet Shared 2 | 183.89 ± 5.02 | 70.61 ± 1.93 | 179.74 and 69.13 | .644 |

The last column tests the conditional label probability
$13/18$ at .01 per panel, two-sided. The counts come from
the upper opening. For each of these five panels and both
clocks also test the discount at $t=.2$ times one, the
cosine and the second polynomial. Use the same two-sided
Hoeffding bound with ranges 1, 2 and 1.5 at .05/30.
None of the thirty errors exceeds its bound.

For example, Duet at three predicts .11508 for the
discounted cosine. The two readings are .10631 ± .00836
and .10651 ± .00837. Using the load discount per face
mark would give .13214. The simultaneous bound .09609
leaves this control open on that comparison alone.

### Forecasting a second detector

We retained the launch, receiver and load counts to predict
the fraction of releases in each of ten groups. Use $x>0$
or $x\le0$ and face counts of zero, 1–4, 5–16, 17–64
or at least 65. For each release spread its weight over
the five counts using the binomial probabilities with $L$
trials and probability $5/13$. The control uses $L$ as
the count. The [calculation](rim_thin.py) saved both
forecasts before scoring the face totals. The original
records contain both counts. This split checks the reader
and its distributional prediction on the same releases.

| Law and $d$ | Largest error | Largest paired standard error | Bound | Largest control error |
| --- | ---: | ---: | ---: | ---: |
| Duet 2 | .00381 | .00416 | .06795 | .12663 |
| Duet 3 | .01375 | .00496 | .09609 | .17513 |
| Duet Shared 2 | .00756 | .00609 | .09609 | .13737 |

Each actual indicator minus its forecast lies between
−1 and 1. Use $\sqrt{2\log(60/.05)/n}$ for the thirty
two-sided comparisons. Even counting the thirty control
comparisons in the same family raises the bounds only to
.07119 and .10067. Every panel distinguishes the control.
We did not assume independent clocks on the same run.

### 2b · Time and radius

The Duet ratio of the two inward increments is .723 on
load and .718 on face. For each proposed ratio $b$ compare
$(N_3-N_2)-b(N_2-N_1)$ using panel means.

| Prediction | Load contrast | Face contrast |
| --- | ---: | ---: |
| Payment, .625 | 4.92 ± 8.21 | 1.82 ± 3.17 |
| Raw, 1.24312 | −26.21 ± 10.61 | −10.25 ± 4.09 |
| Centred, .90704 | −9.29 ± 9.25 | −3.69 ± 3.57 |

The errors use the variances of the three independent
release means with coefficients $b,-(1+b),1$. These are
secondary estimates, with no bound on a single count.
Both clocks use the same path. Their agreement alone
cannot distinguish the centred time prediction from the
payment model at this precision.

The [single listener test](../../openwave/RELAY_DEPTH.md)
also distinguishes a change in the number of releases from
a change of rate by keeping more than a mean. Here, the
pair of addresses predicts a receiver even when a midpoint
and two radial clocks do not. To claim a shared metric we
would need independent ranges and a transverse signal at
matched events that distinguish this description from the
two addresses and their payments. Neither a source of
curvature nor a particle mass is measured by this test.

## Reproduce the comparison

The [compact reports](rim_pages.json.gz) hold 13,488 records.
Each gives the law, two launch homes, receiver and two counts.
The four panels in order are ring, face, deeper and free.
Use the [reader](rim_report.py) to recalculate the tables and
the [tests](test_rim_report.py) to check the original digest
and decisions. Use the other commands for the integer bounds.

```sh
python -m model.candidate_laws.duet.experiments.duet_shared.rim_report
python -m model.candidate_laws.duet.experiments.duet_shared.rim_native
python -m pytest -q model/candidate_laws/duet/experiments/duet_shared
```

We used the Python executables of Duet and experimental Duet
Shared. Duet's `candidate.py` is unchanged from `e07252c9a`
through `9d6d7f1cf`. The unbooked study uses the bounds
from `4193f1930`. These are fresh Level 0 experiments.
No Spindle, Loom or Collider archive supplies the readings.
We used NumPy 2.3.5, Python 3.13 for generation and 3.12
for the Linux checks, with one BLAS thread.

From the repository root, choose a new directory in place
of `trial`. The preparation command copies only the adjacent
panels and uses this description for the new plan files.
For the original adjacent experiments see [the face study](FACE.md).
The two producers below call the full law for every opportunity,
including refusals.

```sh
python -m model.candidate_laws.duet.experiments.duet_shared.rim_report --prepare trial
python -m model.candidate_laws.duet.experiments.duet_shared.rim_trial trial
python -m model.candidate_laws.duet.experiments.duet_shared.rim_read trial
python -m model.candidate_laws.duet.experiments.duet_shared.rim_thin trial seal
python -m model.candidate_laws.duet.experiments.duet_shared.rim_thin trial score
python -m model.candidate_laws.duet.experiments.duet_shared.rim_replay trial
python -m model.candidate_laws.duet.experiments.duet_shared.rim_score trial
python -m model.candidate_laws.duet.experiments.duet_shared.rim_time trial
python -m model.candidate_laws.duet.experiments.duet_shared.rim_release trial
python -m model.candidate_laws.duet.experiments.duet_shared.rim_free_read trial
python -m model.candidate_laws.duet.experiments.duet_shared.rim_report --compare trial
```

The [booked replay](rim_replay.py) checks all 14,760 booked
and 19,242,443 later comparisons. It uses the layout and port
turns from Duet, reconstructs the route by contact distances
and recalculates each outcome in the upper sector. The
[free replay](rim_free_read.py) checks all 2,967,239 comparisons
by a second hand calculation sharing Duet's ledger, turns and
measurement bases. Both check each packet against its manifest.
The compact reports omit the raw packets. A fresh replay can
compare the reports even when the new plan files change the
manifest hashes.

| Original record | SHA-256 |
| --- | --- |
| Ring manifest | `a9c7f37838e0915b6012ebd351295a3eb27f31d0a81bc8736e5494337e821fa3` |
| Face manifest | `03f36d6c96253ba001292847a07c9adadd042692d92fef09064a5178579021e8` |
| Deeper manifest | `fac2e45e6f36a3ca9c503f67db354ad20ddc72fd34b84aa213bc65f82b37ccfa` |
| Free manifest | `064acb6e7396065aacdf50ea5ed902410666cbb6d12faf6f3da43cddebcfdc98` |
| Face count forecast | `dc03580f12d9827f25441c1ff536bfefbd027423648501a6ea90254f62c5ec1d` |
| Uncompressed reports | `f663d04802e5e69fc2aec6d44a6c52ce37de654d509f0bfb0047883c8e13073b` |
