# Can the affected hands supply the missing entropy?

**2a and 2b · Test the slope on the same record.** Keep the
[terminal comparison](FAIR.md) and the calibration of the
[area calculation](AREA.md). A receiver knows the actual
winner. With this label kept, the joint entropy derivative
at equal weights is the difference of the two conditional
entropies. This follows from the chain rule and
$H_{\rm binary}'(1/2)=0$.

[Plan](CAPACITY_PLAN.md) · [Reader](capacity.py) · [Results](capacity.json)
· [Full histories](HISTORY.md)

## How much could the signs change?

The conditional register consists of the current transactions,
winner label, stopping flag, hands and analogue readings. Hold
the past, other comparisons, absolute differences and relative
signs fixed as in [the preparation](FAIR.md). Given a branch
the digital transactions, flag and read requests are determined.
The analogue noises have the same entropy on both branches.
Use the ideal continuous instrument with one common reference
measure for the two branches. The comparison concerns the
entropy of the joint register with its label, including any
correlation of hand answers. Literal counts of rounded files
would require a separate precision analysis.

For $m$ terminal edges, only their $2m$ endpoint hands
can have different answer laws on this write. The [hand
interaction](../../unison_loom/law.py) is local to each pair.
Each affected home has exhausted its contacts. Other hands
have the same marginal law. A [read request](../../../archived_laws/unison/versions.py)
is determined by the transactions. A requested answer has
two possibilities and an unrequested slot has one.
Conditioning on all unchanged answers, either branch can
therefore contribute between zero and $2m\log 2$ nats.
The conditional entropy difference has absolute value at
most $2m\log 2$. This uses no fitted hand probabilities.
Delivery copies and deterministic hashes add no choices.

For stationarity with a linear mean of the two proposed
fixed-volume areas one would need

$$
 |J_s(x)-J_s(x')|\ \le\ \frac{\lambda}{\pi}\,2m\log 2.
$$

This is a necessary condition for the named register and
normalization. It allows the hands their entire entropy
range. A larger observer record containing future writes,
hidden memory, additional preparation costs or an independent
geometric response could change the comparison. The
next opening's loop is a second probe of the same proposed
cut. Its analogue noise has equal entropy in either branch.
No future hand is in the register.

## Use one measured loop twice with its full covariance

Use $y=(P,G,G')$. $P$ is the average of the closing and
next opening average. $G$ is the next loop. Form $G'$ by
rotating the **measured** traces using the
[central identity](FAIR.md#a-direct-identity-for-the-change-of-reading).
This is an estimator from the same readings. There is no
unobserved branch file. Write $V$ for the eight corner
columns, including orientation signs. The electric errors
have covariance $1.5 I_8$. Each loop projection has
covariance $3(13/25)V^TV$, and the cross covariance is

$$
 3 V^T\,\mathrm{diag}\left(
 \frac{4\cos(\theta/3)+9\cos(\theta/2)}{25}\right)V.
$$

The formula follows by rotating independent equal-variance
real and imaginary errors in each block. The [checks](test_diamond.py)
apply the rotation to all four coordinate vectors.

Read the gap $J_s(P,G)-J_s(P-2dP_m,G')$ with $P_m$ the
angular edge matrix. Because the two marginal noise costs
are identical, subtracting cancels their bias. For a
fixed signed weight $w_i$ per encounter, sum the observed
gaps times their weights. The hypothesized absolute limit
on the true sum is $\sum_i |w_i|\,2m_i\log 2\,\lambda/\pi$.

## Simultaneous uncertainty without knowing the means

Stack the data as $y=\mu+Rz$, where $RR^T$ is the calibrated
joint covariance and $z$ is standard Gaussian. For the
weighted quadratic sum $q$ let $H$ be its quadratic matrix,
$A=R^THR$, $b=R^T\nabla q(\mu)$ and
$\hat b=R^T\nabla q(y)$. We have

$$
 q(y)-q(\mu)=b^Tz+z^TAz,\quad
 \mathrm{tr}\,A=0,\quad \hat b=b+2Az.
$$

For $t=\sqrt{2\tau}$, project $\hat b$ along the unknown
but fixed direction $b/\|b\|$ when $b$ is nonzero. Its
one-sided Gaussian tail gives $\|b\|\le\|\hat b\|+2t\|A\|$
except with probability at most $e^{-\tau}$. Use two
tails for $b^Tz$ and two for the centred quadratic form.
A simultaneous radius with failure probability at most
$5e^{-\tau}$ is

$$
 t(\|\hat b\|+2t\|A\|)+2\sqrt{\tau}\|A\|_F+2\tau\|A\|.
$$

For the quadratic bound diagonalize $A$. For either sign,
the centred log moment generating function at
$0<u<1/(2\|A\|)$ is bounded by
$u^2\|A\|_F^2/(1-2u\|A\|)$ from the power series for
$-\log(1-x)-x$. Apply the exponential tail bound with
$u=\sqrt\tau/(\|A\|_F+2\sqrt\tau\|A\|)$. Zero matrices
need no tail allowance. Independence is required across
different meter errors conditional on settings, never
between the two projections of a single loop.

## What survives on the first 24 paired cuts?

Use the predicted gap divided by its forecast variance
as weight. The prediction chooses the direction and
scale only. The observed gaps use all four measured
trace components. Normalize the sum and its bound by
the weighted sum of forecast gaps. The alternate reader
uses only the sign of each prediction. Take
$\tau=\log(5\times142\times2\times2/0.01)$ covering both
weights, both area choices and all histories and groups.

| Histories | Ordinary interval | Hand limit | Corrected interval | Hand limit |
|---|---:|---:|---:|---:|
| Original | 0.595 to 1.338 | 0.0025 | 0.686 to 1.231 | 0.0014 |
| Clock | 0.155 to 1.638 | 0.0031 | 0.382 to 1.459 | 0.0017 |
| Validation | 0.687 to 1.324 | 0.0029 | 0.767 to 1.245 | 0.0016 |
| Receivers | 0.693 to 1.279 | 0.0026 | 0.777 to 1.214 | 0.0015 |
| All 136 | 0.812 to 1.149 | 0.0027 | 0.856 to 1.112 | 0.0015 |

Limits in the table are rounded up. With signs alone the
two combined lower limits exceed 0.795 and 0.830 and
both hand limits are below 0.005. All intervals include
the calibrated forecast of one. **None of the 137 individual
prefixes resolves the mismatch with this conservative
test.** A joint failure rules out simultaneous balance
of this particular kind across the tested cuts. It cannot
assign a failure to every observer.
