# Can a charge and its home compare clocks at reunion?

**The receivers resolve a difference in electric overlap.**
On 407 journeys that return a charge to its departure home,
the endpoint overlap clock would accumulate 8.80 fewer periods
on the travelling arm in total. The integrated version gives
3.79 fewer. Both differences survive the stated meter error
allowance. This is a measurement of a statistical comparison
on the routes. Its conversion to elapsed proper time remains
a hypothesis.

The [identity check](CHARGE_IDENTITY.md) raises a stricter
question. Of the 407 trips, 265 avoid every contact with a
charge of the same sign. The estimates on these trips stay
positive. Their intervals include zero in the enlarged comparison.

**The recorded signs do not settle the clock question.**
The [hand resets](HAND_MEMORY.md) between legs. A proposed
two-hand comparison at reunion could distinguish the accumulated
phases. It needs a coherent traveller and reference that were
never installed on these settlements.

**[What changes with more records?](reunion_clocks/README.md)**
On 288 other L2 starts, both receivers can compare the
complete trains of reset hands over 11,822 returns. The
electric contrast survives the identity check for each
sign of charge. The transfers alone account for it within
the meter bounds. The hands outside the two arms reject the
universal electrical conversions at fixed calibration.

[Route and meter reader](charge_survey.py) · [Clock predictions](reunion.py)
· [Independent checks](test_charge_survey.py) · [Finite algebra](Returns.lean)
· [Survey definition](LABELLED_RULER.md) · [Clock calibration](OVERLAP_CLOCK.md)

## 1 · How the charge comes back

The eight [Spindle settlements](manifest.json) use LF manifest
SHA-256
`ef85f323a14f79bf09aba688bdedbb84afb9e25c174f05976971be1a47210767`.
Receivers 0 and 79 on L1 or 0 and 319 on L2 check the same
delivery. Count each origin report once. Keep the four 80-home
and four 320-home runs separate through reconstruction. Aggregate
their statistics externally.

Start each vacancy and double at the first preparation.
At an odd transfer both loads and hands exchange homes.
A strict repair consumes both marks. End that track. Use
the recorded order within each write and compare addresses
at its boundaries. Close a trip on the first change of address
that returns the same mark to any earlier home on its track.
Start the trip at that home's first occurrence since the previous
closure. Restart the search from the return. Holds at the
departure home cancel. An excursion confined inside one write
does not count. The check propagates tags independently through
the opposite endpoint's account and a different legal schedule.

| Booking | Trips | Writes apart | Estimated endpoint difference |
|---|---:|---:|---:|
| L1-6092 | 8 | 23 | 0.430 |
| L1-7092 | 4 | 7 | 0.043 |
| L1-8092 | 15 | 38 | 0.124 |
| L1-9092 | 3 | 9 | 0.085 |
| L2-6093 | 112 | 282 | 2.587 |
| L2-7093 | 97 | 247 | 2.319 |
| L2-8093 | 91 | 220 | 1.194 |
| L2-9093 | 77 | 204 | 2.015 |

The home arm stays at the return address. For the travelling
arm use the address holding the mark at each opening, before
the three appointments. Both arms start and finish together
on this assignment. A mark may visit multiple contacts during
one write. No duration is assigned to those substeps. The arms
use matching origin labels with one free turn before contacts
as in the [proposed clock](OVERLAP_CLOCK.md). This compares
two events at the same home without synchronizing remote clock
origins. It assumes that carrying the hand between homes can
be represented by these turns. The route alone does not establish
a physical trajectory.

## 2a · Infer the proposed rates from the meters alone

Let $I$ be the vector of mean electric impulses in one write.
At home $i$ let $P_i$ be the sum of squares on its three incident
contacts. Test the rate
$r_i(s)=\exp(-a P_i)$ with $a=s^2/[24(1+s^2)]$.
The endpoint uses $s=1$. The integrated version averages over
$0\le s\le1$. For each trip sum home minus travelling rate.
Separately compare travelling minus home values of $P_i/18$.
This last quantity is the change of central half scalar curvature
for the [labelled statistical ruler](LABELLED_RULER.md) if that
survey is used at the specified write. Here it is the average
of three Gaussian relative entropies. The inference uses those
source distributions. The independent angular survey has only
been exercised on the opening.

Condition on the comparator settings, transactions and routes.
No measured analogue average, loop outcome, closing or hand
sign selects the panel. Keep Bernhard's [electric comparison](OVERLAP_POWER.md)
with independent $X\sim N(I,U)$ from transfers and loops and
$Y\sim N(I,6\,\mathrm{Id})$ from the opening and closing.
Independence of the two openings' difference and average
matters here. These are ideal calibrated continuous detectors.
Write $\mathrm{Id}$ for an identity matrix.

$$
W=U(U+6\,\mathrm{Id})^{-1},\qquad
M=X+W(Y-X),\qquad V=6W .
$$

Then $M$ has covariance $V$ and is independent of $Y-X$.
This follows in each eigendirection of $U$, including exact
directions of zero loop noise. The fusion uses no long forecast
of the nonlinear field. We retain the full spatial covariance
inside each write. Conditional meter errors at distinct writes
are independent.

For the three coordinates $z$ of $M$ with covariance $C$, put
$B=\mathrm{Id}-2aC$. The two unbiased local readers are

$$
\widehat r(s)=(\det B)^{-1/2}\exp(-a z^\top B^{-1}z),
\qquad
\widehat k=(z^\top z-\operatorname{tr}C)/18 .
$$

Diagonalize $C$ and complete the square under the Gaussian
density. Each variance $c$ multiplies the expectation of the
exponential by $\sqrt{1-2ac}$ and restores the original
coefficient $a$ on the squared mean. The prefactor removes
all three multipliers. This also covers $c=0$. Some individual
estimates can exceed one. Clipping them would bias the totals.

### What changes on a round trip?

| Trips | Curvature difference | Endpoint difference | Integrated difference |
|---|---:|---:|---:|
| All 407 | 23.79 [7.86, 39.73] | 8.80 [2.89, 14.70] | 3.79 [1.17, 6.42] |
| 207 vacancies | 11.84 [−1.96, 25.63] | 4.29 [−0.78, 9.37] | 1.86 [−0.45, 4.18] |
| 200 doubles | 11.96 [−1.84, 25.75] | 4.50 [−0.57, 9.58] | 1.93 [−0.38, 4.24] |

These are totals, with simultaneous intervals rounded outwards.
The pooled effect is resolved. Neither mark by itself resolves
a difference with the same allocation. Applying the endpoint
reader separately gives 8.26 from transfers and loops and 32.70
from the much noisier opening and closing alone. These diagnostics
reuse the data and neither carries the pooled interval.

## A finite bound with shared contacts

Treat any one total as $F(G)$ with $G$ a standard Gaussian
vector generating all the errors. The contrast weights count
how often each home occurs on each arm with opposite signs.
Combine coincident terms **before** differentiating. If $b$
is the gradient with respect to the meter vector at a write,
the squared gradient in standard coordinates contributes
$b^\top Vb$. Sum over writes. This accounts for a contact
entering two triples or several trips.

We use the [Gaussian transport inequality](https://www.normalesup.org/~mfathi/docs/improvement%20Talagrand%2C%20revised%20version.pdf#page=1).
For a twice differentiable function with Hessian operator norm
at most $L$, any fixed price $p>0$ and $t>0$ give

$$
\Pr\left\{ F(G)-\mathbb E F >
\frac{\|\nabla F(G)\|^2}{2p}+(p+L)t\right\}\le e^{-t}.
$$

Indeed condition the Gaussian on that event, of probability $q>0$.
Its relative entropy is $\log(1/q)$. Couple a draw $Y$ from
this conditional law to an ordinary $X$ with
$\mathbb E\|Y-X\|^2\le2\log(1/q)$. Taylor expansion at $Y$ and
Young's inequality bound $F(Y)-F(X)$ by
$\|\nabla F(Y)\|^2/(2p)+(p+L)\|Y-X\|^2/2$.
Average and cancel the observed gradient term. Then
$t<\log(1/q)$. Use the same argument for $-F$.

The reader checks $\|V\|\le2$ and $\|C\|\le0.55$ on these
frames. The local Hessian norm is at most $1/9$ for the
curvature and $2a(1-4a)^{-5/2}$ for the exponential.
For the latter use coordinates $\sqrt{a}B^{-1/2}z$. At squared
radius $u$ the factors $e^{-u}$ and $|1-2u|e^{-u}$ are at
most one. Average the bounds with the positive quadrature weights
for the integrated reader. Multiply by two for the covariance
and by the largest sum of absolute weights on any contact,
here two. This follows by bounding the absolute Hessian quadratic
form on each triple and collecting squared edge coordinates.

Use prices 1.5, 0.5 and 0.25, respectively, and $t=\log400$.
For the pooled endpoint reader the squared gradient is 1.6654,
$L\le0.20717$ and the radius is 5.903 after rounding up.
Allocate 18 tails to three totals on each of three panels.
These choices were developed on this archive. The nominal joint
error below 0.05 applies to this fixed procedure, without allowance
for the wider retrospective search.

### Phase and numerical error

On either arm keep only the $n$ openings apart. Stack the measured
triples in $z$. The total true squared mean is at most
$Q=(\|z\|+4.5\sqrt{0.55})^2$ except with probability
$\Phi(-4.5)<4\,10^{-6}$, by projection along the true mean.
Distinct writes on one arm have independent errors. Allocate
814 tails, allowing arbitrary overlap between arms and trips.
Together with $18/400$ this costs less than 0.05.

All $Q$ are below 89. By concavity of $1-\exp(-x/48)$ the deficit
from the fixed clock on each arm is at most
$n[1-\exp(-Q/(48n))]$. Thus each absolute gap is below 1.70
for either overlap clock. This bounds phase wrapping.

The integrated calculation uses 32-point Gauss–Legendre quadrature
on $[0,1]$. To bound its error for the **true** rate, use the
Bernstein ellipse of parameter two on this interval. There
$|\Im s|\le3/8$ and $\Re[s^2/(1+s^2)]\ge-9/55$. Even at $P=120$
the exponential has modulus below three. Expanding in Chebyshev
polynomials on the interval bounds coefficient $j$ by $6/2^j$
by the Laurent coefficient formula on that ellipse. The rule
is exact through degree 63. Positivity and unit weight sum bound
the error of integration by twice the remaining absolute tail.
For the full contrast this is below $10^{-8}$, reserved before
the phase test. The estimator targets the finite quadrature
directly. The arithmetic of the meter and likelihood readers is
floating point.

## 2a · What if equal charges can exchange an unseen tag?

The 407 routes follow the recorded exchanges of the load and hand.
At a contact between two vacancies or two doubles there is no
transfer. An invisible tag could nevertheless take either exit.
For each original trip, follow the charge through **all** contacts
from the first opening through the return, including intermediate
stops within a write. Drop the whole trip if it meets an equal
charge even once. A second restriction keeps trips departing at
or after the fifth close, when the [separate detector reader](CHARGE_IDENTITY.md)
fixes the map. Both restrictions filter the original catalogue.
They retain its choice of first return, which uses the full load history.

The first restriction leaves 5, 1, 4 and 1 trips on level 1 and
81, 66, 62 and 45 on level 2, in table order. Apply the same
readers and prices to five panels, the original three and these
two subsets. Use $t=\log 700$ throughout this comparison. With
30 tails and the same 814 phase tails, the nominal error is at
most $30/700+814\,\Phi(-4.5)<0.05$. The narrower intervals
above apply only to the original family. These are retrospective
checks on overlapping reports.

| Trips | Curvature difference | Endpoint difference | Integrated difference |
|---|---:|---:|---:|
| All 407 | 23.79 [6.77, 40.82] | 8.80 [2.49, 15.10] | 3.79 [0.98, 6.61] |
| 265 without a meeting | 14.41 [−0.73, 29.56] | 5.33 [−0.25, 10.91] | 2.30 [−0.24, 4.84] |
| 224 also after the fifth close | 11.47 [−3.21, 26.16] | 4.21 [−1.19, 9.62] | 1.82 [−0.65, 4.29] |

These intervals resolve the pooled contrast only on the full
set of recorded journeys. They leave the difference on either
restricted set unresolved. They supply no evidence by themselves
that a meeting causes a change in rate.

## 2b · A proposed experiment at one home

Prepare two isolated copies of the Spindle hand register at the
same home before departure, one travelling with the charge and
one waiting. Use the zero and high eigenvectors of the
[free turn](law.py) and the antisymmetric state
$(|0,H\rangle-|H,0\rangle)/\sqrt2$. Allow only the free turn
on these references and route one by the recorded swaps. At
reunion test the initial antisymmetric ray. These extra registers
need shielding from port rotations, link phases and the usual
read-and-reset operation. The hypothesis is that both experience
the same proposed rate at each home before that write's contacts.
There is no corresponding outcome in the archive.

For a proposed gap $d$ the two terms differ in phase by
$\omega d$, $\omega=\pi(3+\sqrt5)/12$. A common accumulated
turn cancels. Return probability is $\cos^2(\omega d/2)$.
The fixed clock gives one. The phase bound above is below $\pi$.
Under the ideal alternative and independent preparations,
the negative log probability of all returns to the initial ray
is at least
$\omega^2(\sum d)^2/(4\cdot407)$ by the cosine bound and
Cauchy–Schwarz. This gives conservative batch counts of 310
for the endpoint clock and 1,896 for the integrated clock to put
the all-return probability below 0.05. Each batch needs separate
preparations on the same recorded settings and one pair per
selected trip. Routes were selected retrospectively. A replay
would have to reproduce those settings independently of the
comparison outcomes. The count excludes preparation, readout
and coherence errors.

### Which trip would be most useful?

On L2-9093 start at home 309 before write 3 and return at the
close of 13. The vacancy's opening addresses are 309, 314, 317,
310, 310, 229, 231, 228, 216, 152 and 311. On the calibrated
[nonlinear forecast](OVERLAP_CLOCK.md) this gives gaps 0.255
and 0.111. It is the largest predicted endpoint gap in the
numerically checked window. This selection used no hand signs.

For the 331 returns ending by write 52 or the earlier stop,
the forecasts give the following design comparison. Count
the actual signs at the two closing addresses along each
journey once, including intervening reads. The receiving home
can be testing a different hand. These are predictions for
the native sampling rule with resets. Positive log gain favours
the ordinary Spindle hand.

| Forecast | Gap sum | Log gain on 1,483 recorded signs | Predicted batches with coherent references |
|---|---:|---:|---:|
| Endpoint | 5.976 | 0.136 | 7 |
| Integrated | 2.580 | −0.076 | 36 |
| Endpoint divided by its history mean | 6.037 | 0.007 | 7 |
| Integrated divided by its history mean | 2.591 | −0.042 | 36 |

These smaller counts use the individual forecast probabilities.
The meter-only bound allows much more uncertainty. Neither the
sign comparison nor a coherent control with a rate inserted by
construction establishes independent proper time. A physical
interpretation needs an independently calibrated clock following
these paths. The charge, its spin, its identity and its rest
energy are separate questions.

~~~sh
p=model.candidate_laws.unison_spindle
python -B -m "$p.charge_survey"
python -B -m "$p.reunion"
python -B -m pytest -q model/candidate_laws/unison_spindle/test_charge_survey.py
~~~
