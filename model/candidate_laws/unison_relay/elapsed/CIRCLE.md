# Can a periodic coordinate account for the travelling phase?

**Yes, on this instrument.** Translation of two harmonics predicts
the same probabilities as internal phase transport on all 777 first
signs in a fresh panel. Two controlled returns even resolve the
difference of the harmonic indices under a fixed angle convention.
They leave open whether a physical compact distance exists.

[Plan](CIRCLE_PLAN.md) · [Acquisition](circle_runs.py) ·
[Settlements](circle_receipts.json) · [Tapes](circle.npz) ·
[Prediction](harmonics.py) · [Scores](harmonics.json) ·
[Inverse](fibre.py) · [Bounds](fibre.json) · [Controls](test_circle.py)

## 1 · One operation, two descriptions

A home has a triplet and a doublet. On each crossing the [same
link](../law.py) that carries the hand gives it a relative phase.
Write the determinant of the triplet transport as $\exp(iz)$.
Use the [recorded lift](../strings/FLUX.md) starting at
$z=(lo-hi)/\sqrt{12}$. The next link increases this angle by the
computed central electric response divided by three. Only the
crossing link is decomposed. The local port pulses and free clock
are unchanged. Reverse the angle on a reverse crossing.

Set $\alpha=z/6$. Removing $\exp(2i\alpha)$ from the triplet and
$\exp(-3i\alpha)$ from the doublet leaves two determinant-one
matrices. Write the two remaining amplitudes as coefficients of
$\exp(2i\psi)$ and $\exp(-3i\psi)$ on a circle of period $2\pi$.
Translation by $\alpha$ reproduces the removed factors exactly.
Every operation before the first read preserves these blocks, so
one can add the signed angles on the actual path. A detector
interferes the two coefficients. A common shift of both indices
contributes only an overall phase. The apparatus sees the difference
$g=m-n$ in these units.

This periodic description uses a specified lift of a block determinant.
It differs from the [scalar dual of the electric readings](../strings/SCALAR.md).
We have no identification between those variables. The earlier
[integer flux](../strings/FLUX.md) also fails conservation on the
tested histories. None of the three constructions supplies a tower
of particles.

## 2a · Test on unaltered random starts

These are 96 new ordinary L0 Relay settlements, 202612508 through
202612603. Thirteen stopped without a write and nineteen after one.
The acquisition checks both service orders and all twenty deliveries.
Of the 777 first signs, 542 occurred on write one and 235 on write
two. Each origin has reference interval $\pi/(6\ln 3)$ per active
write. The reader takes the registered opening and the agreed
offers, slots and contact words through the current write. It
has no seed, future contact, detector draw or sign as input.

The periodic calculation walks forward with the determinant-one
matrices and two harmonics. The [matrix calculation](ordinary.py)
walks backward from the detector with full links. Their probabilities
differ by at most $7\times10^{-16}$ on this run. Shifting both
indices by seven gives the same readings. This agreement is an
algebraic check, so the test against the **actual signs** matters.

| Other gap | Observed log likelihood advantage for 5 | Conditional expectation under 5 | Above ln(400) |
|---|---:|---:|---|
| 0 | 46.982 | 59.921 | Yes |
| −5 | 114.709 | 137.564 | Yes |
| 4 | −1.219 | 3.078 | No |
| 6 | 6.679 | 3.068 | Yes |

The [likelihood argument](README.md#what-changes-without-laboratory-control)
uses four comparisons here. Gap 4 scores slightly better on this
particular panel. The ordinary signs alone do not select five.
These alternatives vary only the transported central phase. The
supplied determinant-one matrices, clock rates and detector fix
the rest of the comparison. We do not assume all alternative
pairs preserve the full determinant constraint.

## Read the gap with both times left free

This is a separate retrospective test on the [two earlier paths
sensitive only to the time sum](INVERSE.md). They start and end
at 3 and 14 respectively. Both use the axial port on their first
leg. The controlled inputs are the three preparation phases and
the terminal uniform probes of the original acquisition. We use
neither the withheld phase nor the shifted contact.

Read the signed angle sum $A$ from the contact record. For a second
check of the lift, take the phase of the ratio of the second and
first triplet link determinants. There is no branch crossing in
this increment. Each L0 edge has two unitary loop contributions
of norm at most $6/5$ each. Removing the full trace bounds the
triplet trace of their skew sum by
$(2\cdot3/5+3\cdot2/5)\,12/5=5.76$ in magnitude.
Including gain and both factors of one third bounds the drift
angle by $(1+5.76/3)/3<1$.

Let $Z$ be the complex contrast obtained from the three thresholds.
For $s=x+y$ and the calibration of the [two-turn reader](INVERSE.md),
let $Z_0(s)$ be the same contrast computed with the crossing
central phase removed. Equivalently multiply the calibrated
matrix contrast by $\exp(5iA)$ to cancel that factor. This step
uses the specified block decomposition. The unknown response
coefficient is then free in

$$
 Z=\exp(-igA)Z_0(s).
$$

First use **only the modulus** to enclose every possible total on
$[0,4.2]$. Subdivide to depth 18 with 144-bit interval arithmetic.
Bound the two mixed coefficients together by their summed norms,
below $10^{-20}$. For every remaining cell use
$-\arg(Z/Z_0)/A$ for the principal gap. The table rounds outwards.

| Return | Total periods | Principal gap |
|---|---:|---:|
| 3 via 4, 202612270 | 1.99957 to 2.00019 | 4.9609 to 5.0199 |
| 14 via 13, 202612408 | 1.99954 to 2.00061 | 4.9916 to 5.0111 |
| 14 via 13, second possible branch | 3.37121 to 3.37235 | 29.4305 to 29.4514 |

Under $|gA|<\pi$ and integer indices, five is the only compatible
gap on either path. The nominal prediction is inside the measured
brackets. The second branch contains no integer. Without the
principal range the intervals repeat at spacings $2\pi/|A|$,
about 603.099 and 116.127 respectively. We make no unbounded
uniqueness claim. In an [arithmetic sensitivity check](test_circle.py)
we rotate the input contrast to gaps 0, −5, 4 and 6. The inverse
then retains the injected value and excludes five in each case.
These controls are calculations on the reader.

**What fixes the individual indices?** With the extra determinant
condition $3m+2n=0$, a gap of five implies $m=2,n=-3$
([Lean](Budget.lean)). The signs alone cannot distinguish (2,−3)
from (9,4). The 3+2 blocks, the normalization of the angle and
the special unitary condition have been supplied. This recovers
a relative response within that apparatus. It leaves the physical
gauge forcing problem open.

## 2b · Would the circle have a measurable radius?

For a geometric test, keep the [static base metric and wall
standards](GRAVITY.md) and add a spacelike circle of constant
radius $R$ with connection $\mathcal A$,

$$
 ds_5^2=ds_4^2+R^2(d\psi+\mathcal A)^2 .
$$

This is a specific Kaluza–Klein hypothesis. Metric and clock
choices matter, as discussed by [Minguzzi, equations 3, 4 and 10](https://arxiv.org/pdf/1502.05521#page=4).
Use signature $(-++++)$. Suppose the travelling rotation measures
five-dimensional proper time, wall standards move horizontally
and the signed link sum equals the connection integral relative
to a stationary reference at the origin. This last calibration
requires a temporal reference for the open path in time.

The positive square can only decrease proper time on a given
projected curve. Thus the [two-return bound](GRAVITY.md#two-returns-to-home-0)
still applies if radar measures the same projected distances.
For a separate test drop the radar assumption and suppose no
lapse exceeds one. If the hand **must close at the same circle
coordinate** in that reference, the vertical length is at least
$R\min_{j\in\mathbb Z}|A+2\pi j|$. Over two wall periods the
integral of the Euclidean norm of the proper time and absolute
vertical length increments is at most two. The triangle
inequality then gives

$$
 t^2+R^2\min_j |A+2\pi j|^2\le4 .
$$

Among all twenty returns, 14 via 13 gives the tightest bound.
For the nominal gap and the original inverse, $t>1.99998435$,
$|A|>0.05410611$ and **$R<0.14619$** in distance units of one
wall light period. This is a conditional ceiling, with no
positive lower bound. It uses no radar onset.

A [single-write return at 19](../latency/loop/README.md) gives
the tighter conditional ceiling $R<0.009352$ with the stated
clock budget and the same fibre closure hypothesis.

**Control.** A free endpoint permits $d\psi=-\mathcal A$ along
the path, at zero vertical cost for any radius. No detector here
checks fibre closure. Internal phase transport already fits the
same signs. An independent observation tying a return to the
same circle coordinate, or a second response predicted from a
common radius, would distinguish a stronger hypothesis. The
present comparison establishes neither a spatial extra dimension
nor a string or membrane spectrum.
