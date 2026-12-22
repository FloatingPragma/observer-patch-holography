# Does the pin exert a restoring force?

**2a · A test on rates.** A detector can register a changing position
even if that channel exerts no force. On Unison Arc, home 0 and the
last home compare [rates, transfers and pin readings](README.md).
Separating three contributions to the next rate is a calculation
on the law using those records and the meter covariance below. The [drift reader](DRIFT.md) follows
a rate into a change of position. This comparison checks the other
direction. Unison Arc is the reference law. The final law has not
been found.

## Measurements and hypotheses

Let $G$ give the [calibrated side differences](../../geometry.py),
$m$ the [pin gain](../../law.py) and $s$ the meter precision.
These settings enter the test. The step size and three response
coefficients do not enter as calibration. Write $Y_t$ for the rates,
$Z_t,U_t$ for closing side and pin readings, and $F_{t+1}$ for
signed transfers at the following opening. Use every adjacent pair
through the stop.

Take a family with unknown side response $h$, pin response $b$ and
transfer gain $g$. Keep the Arc half kicks, with the same coefficient
in both halves for each channel, and keep the meter and recoil laws.
An opening and the preceding close see the same position.
Subtract the [two rate equations](../../../candidate.py). At the true
coefficients,

$$
 R_t=Y_t-Y_{t+1}-hG^T Z_t-bU_t+gG^T F_{t+1}
$$

has no contribution from the incoming motion. Its covariance is

$$
 V=\left(\frac{1+b^2}{s}+\frac{s m^2}{2}\right)I
   +\left(\frac{h^2}{s}+\frac{s}{2}\right)G^T G .
$$

Indeed the two rate errors have variance $1/(2s)$ each. The two
closing imprecisions have variance $1/s$. The side and pin channels
each have two fresh half recoils, each of variance $s/4$ before their
respective maps $G^T$ and $mI$. Condition on the allocation history
and its stop. The opening contrast deciding a split is independent of
the mean. The argument requires these noise assumptions.

## How to choose a direction without using the answer

Use the following opening readings $Z',U'$ including the mean of the
two side copies. For each adjacent pair form three directions

$$
 G^T Z',\qquad (G^T G+m^2 I)^{-1}(G^T Z'+m U'),\qquad -G^T F_{t+1}.
$$

Normalize each to unit length, leaving zero at zero. For the middle
direction also limit the norm of $G w$ to one by scaling $w$ down.
The middle choice is the least squares combination of the two opening
instruments. These are weights on delivered columns. No frequency,
trajectory or hidden sampler value enters.

At the beginning of each comparison one may reveal the motion through
the drift at $t$ and the opening imprecisions at $t+1$. The rate error
at $t$ does not feed that drift. Neither the closing imprecisions nor
the subsequent two half recoils enter this choice of directions.
Thus conditional on what fixes each $w$, $w^T R_t$ is centered normal
of variance $w^T Vw$. Consecutive comparisons share a rate error.
Separate the odd and even starting indices, so within each subsequence
all past residuals are known before revealing the fresh errors.

## Finite simultaneous uncertainty

Let $K$ be twice the largest diagonal of $G^TG$. Squaring each
difference and using $(x-y)^2\le2(x^2+y^2)$ gives
$\|G\|^2\le K$. Write $d=(\max(1,\sqrt K),1,\max(1,\sqrt K))$ and

$$
 \sigma(\beta)^2=(1+h^2+b^2)/s+(1+m^2)s/2,\qquad
 \beta=(h,b,g).
$$

For row $i$ the conditional variance is at most $d_i^2\sigma^2$.
Iterate the conditional Gaussian moment bound within each parity.
Cauchy–Schwarz on the product of the two exponentials then bounds
the moment generating function for the sum by
$\exp(N\lambda^2 d_i^2\sigma^2)$ for $N$ adjacent pairs. No independence
between parities is needed.

Sum the projections of $(G^T Z_t,U_t,-G^T F_{t+1})$ into the three
rows of $D$ and the projections of $Y_t-Y_{t+1}$ into $r$.
By the exponential bound and a union over both tails and three rows,

$$
 |r-D\beta| \le \sqrt{4N\log(6/\alpha)}\, d\, \sigma(\beta)
$$

componentwise with probability at least $1-\alpha$. This also works
for a data-dependent $D$. With $\widehat\beta=D^{-1}r$ set
$c=\sqrt{4N\log(6/\alpha)}\,|D^{-1}|d$ using entrywise absolute
values. Then $|\widehat\beta-\beta|\le c\sigma(\beta)$. The triangle
inequality gives

$$
 \sigma(\beta)\le \sigma(\widehat\beta)+
 \sqrt{(c_1^2+c_2^2)/s}\,\sigma(\beta).
$$

Divide by one minus this last multiplier to get the reported radii.
Return an unresolved result for a singular design or multiplier at
least one. Use $\alpha=0.05/20$ across the full archive.


The [three-gain reader](restoring.py) produces no bounded box on
any of the 16 level 0 to 3 settlements. All four [level 4 boxes](restoring.json)
include zero pin response and unit transfer gain. For example L4-3805
gives side response 0.3333 ± 0.0032, pin response 0.0138 ± 0.459 and
transfer gain 1.006 ± 0.234. The [controls](test_restoring.py) retain
the failed fits.

## A more sensitive test on the uniform reading

The three-gain comparison has to distinguish two nearly parallel
responses. Instead use the vector $v$ with entries proportional to
square roots of the calibrated corner areas, normalized to unit length.
Then $Gv=0$ by direct subtraction. This is the [uniform comparison](../../STANDARD.md)
with **no launch**, and with its restoring coefficient left free.
Every edge term, even a changed transfer or side gain, cancels in
this projection as long as it enters through $G^T$.

Let $P_t=v^T Y_t$. At the boundary following write $t$, average the
closing and next opening pins and project onto $v$ to get $Q_t$.
No new drift occurs between those two position reads. At the true
pin coefficient the residual $P_t-P_{t+1}-b Q_t$ consists of

* the difference of adjacent rate errors,
* two independent pin recoils with total variance $s m^2/2$,
* the averaged pin error times $-b$, of variance $b^2/(2s)$.

All three have zero mean. The sign of each recoil in the residual
is negative. Conditional on the allocation the only time correlation
is the shared rate error. The stops are independent of these projected
noises under the Arc meter assumptions.

For $T$ writes take $t=1,\ldots,T-1$. The rate difference matrix times
its transpose has 2 on the diagonal and $-1$ on adjacent entries.
The normalized rows

$$
 q_j(t)=\sqrt{2/T}\sin(j\pi t/T)
$$

diagonalize this matrix with eigenvalues $4\sin^2(j\pi/(2T))$.
The [reader](uniform.py) uses the first 16 rows or all rows if fewer.
This low-frequency comparison was chosen after seeing the weak
three-gain bounds. It uses no predicted frequency or fitted line shape.
For each such row take $y_j=\sum_t q_j(t)(P_t-P_{t+1})$ and
$x_j=\sum_t q_j(t)Q_t$. Then

$$
 y_j-b x_j \sim N\left(0,\frac{2}{s}\sin^2\frac{j\pi}{2T}
                    +\frac{s m^2}{2}+\frac{b^2}{2s}\right).
$$

This is a distribution of the contrast. Conditioning on the full
sequence of regressors would generally invalidate it. Invert the
two-sided normal inequality for each row and intersect the complete
quadratic solution sets. Retain disconnected answers. A tail pair
of size $0.05/(20\cdot16)$ gives at least 95% simultaneous coverage
over this family for the fixed procedure. The [checks](test_uniform.py)
use dense covariance multiplication and arithmetic controls with zero
and reversed pin response in the presence of large side changes.


## The turn of the uniform response

The [eight positive intervals](uniform.json) are on L2 seeds 1803,
3803 and 41003, L3 seeds 1804 and 41004 and L4 seeds 2805, 3805 and
41005. The other twelve settlements allow zero.

To combine the instruments, take a common drift coefficient $a$,
restoring coefficient $b$ and hand phase $\theta$ for the four
settlements **within** a level. The [drift comparison](INTERVAL.md)
measures $a$ from individual corner rates and pin displacements.
Under a spatially common drift it applies to the uniform reading too.
For the homogeneous response of the projected pin and rate, write
$Q,P$ for the signal parts at a closing boundary and its preceding
rate read. Removing the additive errors in this derivation gives

$$
 P'=P-b Q,\qquad Q'=Q+aP'.
$$

The matrix has determinant one and trace $2-ab$. For $0<ab<4$
the eigenangle on the positive branch is
$\omega=2\arcsin(\sqrt{ab}/2)$. This infers the angle from two
directions of a linear response. It requires neither a resolved
spectral line nor equality of the two gains.

Take the [adjacent reset pairs](INTERVAL.md) in both windows.
For $n=2^L$ count gaps from zero after the first write. The union
uses $[0,0.5),[2.5,3.5),[4.5,6),[9.5,10)$ in units of $n$.
Count the common left wing only once. Pool each axis over the four
histories. Conditional on the triggers, take independent fresh sign
draws with plus probabilities $(1+\cos\theta)/2$ on even homes and
$(1-\sin\theta)/2$ on odd homes. Intersect the inverted exact binomial
limits on $[0,\pi/2]$. This calibration applies to the Arc hand.

The [joint reader](scales.py) regenerates both inputs from the two
receipts. Use risk 0.0001 for each of 20 drift sets, each of at most
320 two-sided force tests and each of 12 binomial tails on levels
2 through 4. Thus the following [joint bounds](scales.json) have
at least 96.48% simultaneous coverage for the fixed procedure under
these instrument and sampling assumptions. Overlap between the
comparisons is allowed. The data were already public when the
analysis was designed. The coverage calculation applies to this
procedure, with no adjustment for choosing it after exploration.

| Level | Drift $a$ | Restoring $b$ | Hand $\theta$ | Response $\omega$ per write | $\omega/\theta$ |
| --- | --- | --- | --- | --- | --- |
| 2 | 0.05164–0.07590 | 0.02076–0.11943 | 0.39195–0.61347 | 0.03275–0.09524 | 0.05339–0.24298 |
| 3 | 0.02936–0.03303 | 0.01723–0.04576 | 0.50116–0.56301 | 0.02249–0.03888 | 0.03995–0.07757 |
| 4 | 0.01512–0.01555 | 0.01186–0.02375 | 0.49925–0.53163 | 0.01339–0.01922 | 0.02519–0.03849 |

Angles are in radians. Endpoints are rounded outwards. At levels 0
and 1 the force sets allow zero and some hands lack complete windows.
Level 4 lies below both levels 2 and 3 even in hand units.
The [registered controls](test_scales.py) $a=b=m/3$ and
$\theta=\pi/6$ survive each comparison.

## How much room remains for another term?

Consider adding a nonnegative constant $\xi^2$ to the coefficient
$a^2$ in the second difference of the uniform response, holding the
drift, noise and side cancellation fixed. This choice requires
$\xi^2=a(b-a)$. For the largest allowed $b$, clamp $b/2$ to the
drift interval to maximize the right side. The resulting upper
limits on $\xi$ are 0.05972, 0.02194 and 0.01142 per active write
at levels 2, 3 and 4. Zero survives throughout.

This test addresses one uniform scalar channel with an installed pin.
It gives no bound on a species in another channel. Its clock counts
turns between matched events. Proper duration, spatial propagation,
charge, spin, stable identity and a separate rest energy remain open.
The [comparison without the round chart](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_weave/RESTORING.md)
also estimates the calibration from the delivered records and tests
Weave separately.
