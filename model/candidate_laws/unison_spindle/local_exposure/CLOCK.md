# Can a reader tell which exposure is greater without counting reports?

Give the reader the two changes at the boundaries and the mean
force in each interval. Hide the lengths and the amount of noise
left in each mean. This gives a [second comparison](COUNT_FREE.md)
on the shared electric readings of Unison Spindle and Unison Loom.
The final law has not been found.

## 2a · Observer measurements

Use the [station readings](DESIGN.md) in chronological order.
The three channels in each interval are the change on the opening
instrument, the change on the closing instrument and the mean force.
Choose an axis with one of the change instruments. Use that same
axis in both intervals. Apply any reversal to the held change and
the mean force together.

Divide each held change by $\sqrt{6}$. Divide each mean force by
the noise scale of a **single** projected loop reading on that
axis. Write $x$ and $y$ for the resulting two-component vectors.
The [inference routine](blind.py) has no input for how many reports
contribute to a mean. The station uses a count to form its average.

Condition on the settings and the readings used to choose the axis.
Under the detector model

$$
 x \sim N(a,I),\qquad y \sim N(b,\Sigma),\qquad
 x\perp y,\qquad 0\preceq\Sigma\preceq I .
$$

Indeed the two boundaries of each interval use disjoint Gaussian
errors. The separation of the two intervals also makes the loop
errors independent. Each average has variance at most that of
a single reading. The upper bound allows unequal precision. The
calibrations and the common axis ensure that the change and force
have the same scale factors in both intervals.

### A test that allows an arbitrary overall conversion

Suppose the first exposure relative to the second is $r\geq0$.
Allow a different gain $g$ on every pair. The null hypothesis gives
$a_1=g r b_1$ and $a_2=g b_2$. We use only the necessary condition

$$
 a^\top Jb=0,\qquad Jy=(y_2,-r y_1)^\top/\max(1,r).
$$

For a fixed real $t$ choose $u\geq0$ with $t^2=2u(1+2u)$. The
factor

$$
 E_t=(1+2u)\exp\left(t x^\top Jy-u(\|x\|^2+\|Jy\|^2)\right)
$$

has expectation at most one. To see this, condition on $y$ and
write $z=Jy$. Completing the square for the two coordinates of $x$
gives a factor $1/(1+2u)$ from the normal density. This cancels
the prefactor. The coefficient of $\|z\|^2$ vanishes by the
choice of $u$. The conditional expectation is

$$
 \exp\left(\frac{t a^\top Jy-u\|a\|^2}{1+2u}\right).
$$

Now average over the mean-force errors. The term $t a^\top Jb$
vanishes. The logarithm of the expectation is

$$
 \frac{t^2 a^\top J\Sigma J^\top a}{2(1+2u)^2}
 -\frac{u\|a\|^2}{1+2u}\ \leq\ 0 .
$$

Here $\|J\|\leq1$ and $\Sigma\preceq I$. Thus neither the unknown
force means nor their actual noise variances are needed to bound
the error. The proof uses the Gaussian electric noise and requires
the independence stated above. The [Lean identities](ExposureNoise.lean)
check the algebra of the square and cancellation. The integration
and the calibration assumptions are separate. The [tests](test_blind.py)
also integrate the factors by numerical quadrature for both orders
of unequal noise.

### Covering the ratios

For each of the 18 signed values of $t$ in the plan multiply
the factors over the independent station pairs. Average the
products. Markov's inequality bounds the chance of a value at
least 10000 by 0.0001 at the true ratio. Inversion gives a
confidence set for this ratio. One interval for the whole group
requires a common relative response. Individual gains and force
means may differ.

For $0\leq r\leq1$ the log of each product is a concave quadratic
in $r$. For $r\geq1$ use $1/r$ instead. On either compact half
the smaller endpoint gives a lower bound. If the quadratic
coefficient is $-c$, the larger endpoint plus $c$ times the squared
width divided by four gives an upper bound. Combine the bounds
after exponentiation. Keep uncertain cells down to width $1/65536$
and include both limits. Only cells whose lower log evidence
exceeds the cutoff by more than $10^{-8}$ are discarded. This is
a numerical guard in a double precision calculation.

## 2b · Shared geometry

The reader tests the order of two **accumulated responses**.
It does not see report counts, labels of the experiment, inferred
speeds, a force forecast or angles from the hands. The two
intervals share a station. A change in that station's calibration
between the intervals can imitate a change of exposure. A linear
response per local report also predicts an order. The comparison
cannot by itself distinguish those possibilities from elapsed
proper time.
