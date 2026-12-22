# Energy between two cuts with the same particle counts

On the [instrumented replicas](../fringe/README.md) the mean
rise of calibrated $K+V$ is at least **4.23 action units** on
the selected intervals. This excludes one simple use of that
quantity as proper energy. The value depends strongly on the
energy convention for the discrete update.

[Plan](PLAN.md) · [Reader](read.py) · [Measurements](result.json)
· [Independent central calculation](test_central.py)
· [Physical assumptions](BALANCE.md) · [Finite algebra](Balance.lean)

## 1 · Measurements used for selection

Homes 0 and 79 have the shared deliveries. Each write has
reference modular interval $\pi/(6\log 3)$ at its origin.
Retrospectively search the first 22 active closes or earlier
consent on each history. Require nonzero transfers, both signs
present and no opposite loss between endpoints. Choose the
largest predicted $K+V$ rise using only the first opening
differences and the recorded transfers. A separate derivative
and exponential and a shift of one floating point spacing pick
the same endpoints. Their changes in predicted rises are below
$2.2\times10^{-12}$ on these early cuts.

All 32 histories qualify with 974 transfers in the intervals.
The selection favours large increases. The test asks whether
the proposed conservation inequality holds on **every** such
interval. It does not estimate a typical rate of change.

## 2a · Measurements withheld from selection

| Mean change | Result in action units |
|---|---:|
| Central kinetic | 2.698 estimate, lower limit 1.376 |
| Other kinetic | 1.760 to 2.683 |
| Loop potential | 1.1964 with error bound 0.0999 |
| Total | Lower limit 4.233 |
| Total less the known gradient part | Lower limit 4.089 |

For the [return and closing circuit](../fringe/README.md)
use opposite weights at the selected endpoints. Allocate 0.002
each to the all-write guard, selected binomial intervals, pooled
linear kinetic contrast and pooled potential contrast. Both
preparations in each matched start have separate probe streams.

For the central component use the [electrical instruments](../cycles/METHOD.md).
The entering offers' differences and earlier closing errors can
determine the paths. Keep only the next opening means $Y$, the
final close and the imaginary loop combination $Z$. Discard
the common first loop, leaving independent scored errors in the
two branches. Treat cut one as free. For the circulating
modes of $BB^\top$ with eigenvalue $d>0$, let $a=13d/25$ and
$A$ take successive differences between cuts 1 to $T$. The
projected $Y$ and projected kick observations $L=f-BZ$ from
write two onwards have noise variances 3 and $3a$ respectively.
Here $Y$ has all $T$ cuts and $L$ has $T-1$. Weighted least
squares gives

$$
M=(I+A^\top A/a)^{-1},\qquad
\widehat e=M(Y+A^\top L/a),\qquad
\mathrm{Cov}(\widehat e)=3M .
$$

Keep both endpoints together. Stack these estimates into $X$
with mean $\mu$, block diagonal covariance $C$ and signs
$S=\mathrm{diag}(-1,1,\ldots,-1,1)$. With $n=32$ the central
estimate adds $(X^\top S X-\mathrm{tr}(SC))/(12n)$ to the mean
gradient energy change. The latter follows from cumulative
transfers orthogonal to the loop span and contributes 0.14359.

For clarity set $B_*=C^{1/2}SC^{1/2}$, $b=\|B_*\|_{\rm op}$,
$R=\mu^\top S C S\mu$, $Q=X^\top S C S X$ and $t=\log 1000$.
Each tail below costs 0.001.

$$
Q-\mathrm{tr}(B_*^2)\ \ge\
 R-\sqrt{(4\mathrm{tr}(B_*^4)+8b^2R)t},
$$

$$
X^\top S X-\mathrm{tr}(SC)-\mu^\top S\mu\ \le\
 \sqrt{(4\mathrm{tr}(B_*^2)+8R)t}+2bt .
$$

To see this, diagonalize each centred Gaussian quadratic into
independent terms $d_i(Z_i^2-1)+2u_i Z_i$ with standard normal
$Z_i$. Completing the square gives log moment at $s>0$ at most
$s^2\sum_i(d_i^2+2u_i^2)/(1-2s\max(0,\max_i d_i))$
when the denominator is positive. Apply the exponential tail
bound to the negative of the first quadratic, whose matrix
is $-B_*^2$ and whose squared linear coefficient norm before
the factor two is at most $b^2 R$. For the second use $B_*$
and $R$. Invert the first inequality for an upper limit on
$R$ and use it in the second. A union bound allows reuse of
the measurements. Together these are 99% conditional limits
for this experiment alone.

## How much depends on the field update?

The [follow-up](correction.py) uses the same cuts and the
[modified energy identity](../exchange/README.md). For the
correction $C_*=-h\langle E,G\rangle/2$ based on the loop
gradient $G$, define $H_*=K+V+C_*$. The [conditional calculation](correction.json)
from the opening differences and transfers gives

$$
\Delta(K+V)=5.1261,\quad\Delta C_*=-3.9361,\quad
\Delta H_*=1.1900=1.1678+0.0222 .
$$

The last two terms are midpoint work and the summed integration
remainder. Thus much of the predicted rise disappears on changing
the energy convention. Independent of the forward calculation,
the native work reading is 1.397 ± 0.091 using both instruments,
or 1.467 ± 0.187 using the opening instrument alone. These are
conditional standard errors. The joint reading exceeds the
prediction by 2.53 errors. The covariance includes both arms'
weights on the shared first loop. The work and central kinetic
estimates share data. The correction and remainder are computed
terms and have no separate detector here.

## 2b · A restricted implication for gravity

Suppose synchronized cuts describe a closed comoving domain
with conserved stress, nonnegative integrated pressure work and
no inward supply. Then proper energy cannot rise. Counting
$K+V$ once with a fixed positive conversion and adding just a
constant rest energy per sign fails this test. Under those same
assumptions another sector must lose at least the measured mean
rise. The bound on $K+V$ cannot be applied unchanged to $H_*$.

The [balance and curvature identities](BALANCE.md) explain why
that loss can cancel the total source change. A growing surveyed
region can admit new flux. Pressure, lapse, synchrony and the
identification of proper energy are open on this law. The
[native rest experiment](../rest/README.md) separately asks
whether ordinary particle motion can pay for the work.
