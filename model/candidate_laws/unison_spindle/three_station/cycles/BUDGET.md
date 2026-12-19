# A work reading with two electrical instruments

Use the [return selections](README.md) without looking at the
electric averages, closing reports or loop readings. The preparation,
layout and opening differences determine the paths, stopping and
the noiseless central electric signal $E_t$ at closing $t$.
Under the [Spindle instrument](../../../unison_loom/law.py) the
error in the opening average $O_t$ is independent of the opening
difference. The closing $C_t$ and $O_{t+1}$ measure $E_t$
with independent errors of variance 3. Their mean $Y_t$ has
variance $3/2$. These conclusions use the stated Gaussian model.
They would need rechecking under feedback from any of these
meter errors to the path.

## 2a · Two conventions for work

Set $F_{te}$ to the lower home's gain, signed and of magnitude
one on selected moves. Elsewhere set it to zero. For $n$ moves
the [two prices](../../regular_ball/WORK.md) give

$$
 W_f=n/12+\sum_{te} F_{te}Y_{t-1,e}/6,\qquad
 W_m=\sum_{te} F_{te}(Y_{t-1,e}+Y_{te})/12.
$$

Thus the weights on $Y_t$ are $F_{t+1}/6$ and
$(F_t+F_{t+1})/12$. Multiply their squared norms by $3/2$
for the variance. In particular a move immediately followed by
its reverse on the same edge cancels a shared error in $W_m$.
For either original instrument alone the factor is 3.
All 24 contrasts between the two original instruments in
[the report](work.json) are below 2.23 standard errors in
absolute value. These are exploratory estimates. The one-sided
Gaussian tail at five standard errors is below $3$ in ten million
for a specified estimate. This describes the conditional precision
and omits calibration uncertainty.

The [central balance](../../../unison_loom/BALANCE.md) reads
$E_t-E_{t-1}=f_t-K_t$ for the **entire** observed current $f$.
The kick $K_t$ is measured independently by the signed sum over
the two adjacent corners. For each corner, use its orientation
times $2/m$ for a ring of length $m$, times the combination
$(2\Im A-3\Im B)/5$ of its two traces. That combination has
variance $39/25$. Combine all signed weights at each corner and
write before taking squared norms.

The mean of $W_f-W_m$ equals $\sum_{te} F_{te}K_{te}/12$
because $F_{te}f_{te}=F_{te}^2$. The difference between this
loop estimate and the electrical one is within 1.81 standard
errors for all three panels on each of four histories. The
loop errors are independent of the electrical errors.

### Two-move returns

Take the first move at $t$ with gain $s$ and the reverse at
$u>t$. Between them, any appointment on this edge holds the
charge at the far end. The total gain there between these two
moves is zero. Thus on this edge

$$
 E_{u-1}-E_{t-1}=s-\sum_{j=t}^{u-1}K_j,\qquad
 W_f^{\rm loop}=\frac{s}{6}\sum_{j=t}^{u-1}K_j,\quad
 W_m^{\rm loop}=W_f^{\rm loop}-\frac{s}{12}(K_t-K_u).
$$

The [electric only estimates](work.json) across all four
preparations give 17.54 ± 9.45 and 19.26 ± 4.93. Neither
exceeds five standard errors. The midpoint loop estimate does,
on the pooled sample. Each sphere separately falls below five.

## Does a constant allowance per move work?

A missing energy supply could pay a fixed amount on each
occasion. Let the predicted work per trip be a linear combination
of one constant, number of moves, number of holds and the
difference between the two endpoint write labels. Count contacts
after the first hold through the last, inclusive of the latter.
Allow separate coefficients with either sign for each charge on
each sphere. This is an exploratory test of an exact account.
An extra random energy input changes the noise model.

**Single reports.** Use the opening average and closing at each
selected transfer separately. The works $W_f,W_m$ use
$O_t$ for the incoming reading and $C_t$ for the outgoing one.
Their marginal variances on trip $i$ of length $n_i$ are
$n_i/12$ and $n_i/24$. No two trips share a raw report.
The residual sums of squares after dividing by these variances
and fitting by weighted least squares are 2,208.89 and 2,363.48
on 2,016 remaining degrees of freedom. The chi-square upper
tails are 0.00156 and $1.02\times10^{-7}$.

**Using both readings of each field value.** Test every
interpolation $(1-a)W_f+aW_m$ with $0\le a\le1$. Each move
has weight $F(2-a)/12$ on the previous $Y$ and $Fa/12$ on
the current one. Let $D$ be diagonal with entries $n_i$.
For each pair of moves on the same edge in consecutive writes,
add the product of their gains to both entries $B_{ij},B_{ji}$
for their trips, twice on the diagonal for the same trip.
The joint covariance is

$$
 \Sigma(a)=D/24+a(2-a)(B-2D)/96.
$$

For any vector $v$ the cross term $2F_{te}F_{t+1,e}v_i v_j$
is bounded by $v_i^2+v_j^2$. Each move has at most two neighbours.
Hence $B\le2D$ as forms and the covariance decreases in $a$.
It stays positive definite because the earliest nonzero move
of any weighted sum has an uncancelled incoming coefficient.

Split the price range into 32 equal intervals. Within each,
using the left endpoint covariance gives a lower bound on the
weighted residual for every choice of coefficients. In that
fixed metric the work vector is affine in $a$. Projecting away
the allowance columns leaves a squared norm quadratic in $a$.
Minimize it over the interval. Take the smallest bound on each
sphere and sum. This even allows a separate mixing fraction on
each sphere.

| Settlement | Lower bound | Degrees of freedom |
|---|---:|---:|
| L3-1804 | 730.82 | 660 |
| L3-2804 | 308.86 | 321 |
| L3-3804 | 668.09 | 526 |
| L3-41004 | 616.01 | 509 |

The second history alone leaves the account open. Using
unrounded values, the external sum is at least 2,323.80 on
2,016 degrees of freedom. If any such account were correct,
the statistic at its true price would have the stated chi-square
law and be at least the calculated bound. Thus the upper tail
for this test is at most $1.83\times10^{-6}$. No assumption of
independence between prices enters. This comparison reuses the
same records as the single-report calculation.

[Fit](budget.py) · [Direct covariance check](test_work.py)
· [Implication for the source](README.md#2b--implication-for-a-source-of-gravity)
