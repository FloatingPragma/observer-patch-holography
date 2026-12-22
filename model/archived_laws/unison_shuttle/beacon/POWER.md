# Uncertainty of the held response comparison

The [front test](FRONT_PLAN.md) compares two predictions of
squared discrepancy from the omitted-transfer forecast. The
interval below covers the difference of their conditional
mean squared errors. Its uncertainty comes from the target
meters. It describes one held history and one fitted pair.

## 1 · Conditioning and the detector model

Fix the three training surveys, the test geometry and the
inputs to the omitted-transfer forecast $p^0$. For the test
history condition on the initial preparation, all opening
**differences** and the errors of the guiding closes. In
[Shuttle](../law.py) these determine the appointments, gains,
stop, selected transfer and ideal field evolution. The
[decoder](drive.py) uses the first opening differences and
the recorded gains. Neither fitted curve uses the target
meter errors to set its parameters.

At each edge the two opening errors are independent Gaussians
of variance 6. Their mean and difference have zero covariance
and are jointly Gaussian. The mean error therefore retains
variance 3 under this conditioning. This holds even at the
first label, when the opening difference initializes the
links. The scored window starts after the selected transfer.
The four real loop errors are fresh independent Gaussians of
variance 3 per corner and write. They never guide the process.
Use each scalar once in a comparison, counting a shared
report only once. A second receiver checks that same report.
Using a steering close as an independent meter here would
invalidate this argument.

For one instrument write the resulting $n$ readings as

$$
X_i=Y_i-p_i^0=\mu_i+\varepsilon_i,\qquad
\varepsilon_i\ \text{independent},\qquad
\varepsilon_i\sim N(0,3).
$$

Here $\mu_i$ is the true conditional mean of the meter minus
the fixed numerical forecast. No exact solution for this
mean is required. The excess $R_i=X_i^2-3$ has mean $\mu_i^2$.
Numerical drift, a wrong response law and the omitted transfer
can all contribute to this discrepancy.

## 2a · A simultaneous interval for the loss difference

For two fixed predicted curves $a,b$ let $w_i=a_i-b_i$.
A positive value of the following contrast favours $a$,

$$
D=\sum_i [(R_i-b_i)^2-(R_i-a_i)^2]
  =\sum_i w_i(2R_i-a_i-b_i).
$$

Its expectation replaces every $R_i$ by $\mu_i^2$. This is
also the loss difference against the unknown mean curve,
since the variance of $R_i$ cancels. The random deviation
$D-\mathbb E D$ equals $2S$ with

$$
S=\sum_i w_i(X_i^2-3-\mu_i^2).
$$

Put $B=\max_i|w_i|$, $M=\|(w_i\mu_i)_i\|_2$,
$v=18\sum_i w_i^2+12M^2$, $c=6B$. If $B=0$, the contrast
and halfwidth both vanish.

### Two tails with the true variance

For $s=\lambda w_i$ with $|6s|<1$, completing the square
in the Gaussian integral gives

$$
\log\mathbb E e^{s(X_i^2-3-\mu_i^2)}
=\frac{-\log(1-6s)-6s}{2}
 +\frac{6s^2\mu_i^2}{1-6s}.
$$

The power series for the first term is bounded above by
$9s^2/(1-6|s|)$, since the coefficients of powers of
$6s$ from degree two onward are at most $1/4$ in magnitude.
Summing over independent readings gives, for $0<\lambda<1/c$,

$$
\log\mathbb E e^{\pm\lambda S}\le
\frac{\lambda^2 v}{2(1-c\lambda)}.
$$

Use the exponential Markov inequality with
$\lambda=\sqrt{2t/v}/(1+c\sqrt{2t/v})$ in each direction.
Then

$$
\Pr\{|S|>\sqrt{2vt}+ct\}\le 2e^{-t}.
$$

Take $\alpha=0.01/42$ and $t=\log(4/\alpha)$. Both tails
together use at most $\alpha/2$.

### Estimating the unknown variance

If $M>0$, take the fixed unit vector $u=(w_i\mu_i)_i/M$.
The projection of $(w_iX_i)_i$ on $u$ is $M+G$, where
$G$ is centred Gaussian with variance
$3\sum_i u_i^2 w_i^2\le 3B^2$. This projection is at most
$\|(w_i X_i)_i\|_2$. A **one-sided** Gaussian bound therefore
gives, except on an event of probability at most $\alpha/2$,

$$
 M\le\widehat M=\sqrt{\sum_i w_i^2(Y_i-p_i^0)^2}
      +\Phi^{-1}(1-\alpha/2)\sqrt3\, B .
$$

The same inequality holds automatically for $M=0$.
The observer computes only the right side. The unknown
projection direction is used solely in the proof.

Set $\widehat v=18\sum_i w_i^2+12\widehat M^2$. Wherever
both bounds hold, $\widehat v\ge v$ and the interval for
$\mathbb E D/n$ is

$$
\boxed{\quad \frac{D}{n}\ \pm\
\frac{2}{n}\left(\sqrt{2\widehat v\log(4/\alpha)}
                 +c\log(4/\alpha)\right).\quad}
$$

This union of error events permits the same readings in
$\widehat v$ and $D$. Conditioning the tail test on the
estimated variance would require a different argument.
A further union over 21 pairs on each of two instruments
costs at most 0.01. Reuse across pairs requires no assumption
of independent comparisons.

## 2b · Domain of the guarantee

The calculation assumes the ideal Gaussian instrument and
fixed target forecasts under the stated conditioning. A
comparison selected using the held residuals, extra curves
tuned on those residuals or an uncounted duplicate of a
measurement would need a new analysis. The error allocation
covers the 42 comparisons in this plan on previously studied
histories. It gives no sampling interval for a new sphere.

Rounding and the use of pseudorandom numbers in a concrete
run are outside the Gaussian proof. The interval treats the
computed $p^0$ as fixed. The [numerical comparison](PRECISION.md)
explains why implementing the same equations differently
can change that forecast. Check agreement for the actual
omission window before interpreting a measured discrepancy.
Even a resolved preference among these curves alone supplies
no individual signal arrival, radial distance or gravity
calibration.
