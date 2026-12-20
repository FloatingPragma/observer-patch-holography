# Can a change of meter keep the responses separate?

Homes 0 and 319 compare the same opening inputs to a sequence
of loop reports in each settled Spindle delivery. One observer
can compute every single-start contribution. The experiment
combines independent preparations outside the model. The same
reports occur in the Loom control and count once. The final law
has not been found.

[Opening calculation](CIRCUITS.md) · [Local plan](PLAN.md) ·
[Electric plan](PHASE_PLAN.md) · [Spatial plan](SPATIAL_PLAN.md)

## 2a · What the error bars mean

Align active origin reports by convention and withhold the
actual loop answers when computing the weights. Condition on
the layout, orders, loads and opening contrasts. Retain every
start with eight reports, including the first at lag zero.
In the [unpulsed law](../../unison_loom/law.py) the same electric
mean enters the two opening reports. Their ordering therefore
depends only on the two fresh errors, up to numerical ties.
A tie invalidates this reasoning. The later stop depends on
the transfers. No trace error enters a load update or sets
the stopping point.

Assume the specified continuous detector distributions. Each
real trace has independent Gaussian error of variance three.
The tests of matrices below concern means over those errors
**at the actual settings**. They allow every preparation,
corner, transfer and report to have its own noiseless answer.
The inputs can overlap and the histories need not be stationary.
These errors do not cover variation under drawing a new set of
preparations. In particular, the first two Hermite polynomials
of even positive degree are orthogonal before the duration cut.
Their empirical cross term can be nonzero.

## A rank test with nuisance directions

Centre the two inputs separately at each corner across starts.
Stack them in X with a row for each start and corner. If
$X^TX=LL^T$ by Cholesky, $Q=XL^{-T}$ has orthonormal columns.
At lag t arrange the two measured real values as columns of
$Y_t$ in the same order. Then

$$
R_t=Q^TY_t/\sqrt3
$$

has four independent standard normal errors. The eight matrices
use separate trace errors. The same construction works for the
two-step source averages and for the electric comparison given
its settings. Each input basis rotation gives the same singular
values. [Scoring code](response.py)

For one matrix of mean rank at most one, take a fixed unit
vector in the right kernel of the mean. The smaller squared
singular value cannot exceed the squared length along that
vector, distributed as chi-square with two degrees of freedom.
The same reasoning applies after summing five lags and dividing
by $\sqrt5$. For the first report only, the [port product](response.py)
predicts all four means using the entire contrast setting.
The squared residual has four degrees of freedom.

## Could any two fixed linear combinations avoid mixing?

Suppose there are fixed invertible matrices B and C, and two
arbitrary scalar responses $a_t,b_t$, with

$$
E[R_t]=B\,\mathrm{diag}(a_t,b_t)\,C .
$$

This includes every pair that could be made diagonal by fixed
changes of the two source and receiver coordinates. It allows
arbitrary gains and timings. In particular changing a common
clock cannot repair a violation by relabelling the same reports.

The eight flattened mean matrices must then lie in the span of
two fixed four-vectors, one for each diagonal entry. Stack
the measured rows in T. The sum of the two smaller squared
singular values is the squared distance to rank at most two.
Under the hypothesis this distance has an upper tail bounded
by the chi-square tail with **twelve** degrees of freedom.

To see this, make a fixed orthogonal change of columns putting
the entire mean in the first two. The last two are independent
standard Gaussian columns. Project them onto the span of the
**measured** first two columns, keeping those first columns.
They have rank two almost surely. Conditional on them, the
squared residual of this particular approximation has
$2(8-2)=12$ degrees of freedom. The best approximation can
only improve it. A failure to reject rank two would not prove
that a diagonalization exists.

A matrix-space failure concerns a shared pair of responses on
this finite design. Different local time dependences mixed in
the pooled readings can also produce a failure. The argument
does not identify the number of particle species or exclude
an interacting field.

## Control at fixed load history

Under the signs-only hypothesis in the [plan](PLAN.md), condition
on the initial signs and the settings determining the load
history. The first absolute contrasts remain independent half
normals, also after the duration cut. The measured outcome under
this hypothesis contains no information about those magnitudes.
Thus the actual magnitudes and 1,999 fresh draws have exchangeable
scores. Recompute the centring and projection after each draw.
Include the original when counting outcomes at least as large.
This calculation keeps the observed detector reports exactly
as delivered. No simulated answers come from the null model.

## Which electric phase should the receiver undo?

Use the [determinant identity](../../unison_loom/DRIFT_TEST.md).
At each corner the initial phase $\theta_0$ is the signed sum
of the starting contrasts in radians. A step adds one third
of the signed closing electric circulation. The two block
determinants have phases $+\theta$ and $-\theta$ respectively.
A doublet trace times $e^{i\theta/2}$ is real in its noiseless
frame. The real height is free at every step.

For the [timing check](phase.py), condition also on the
first trace and the next-opening averages used as selectors.
For either tested timing, under its own null negate every
centred closing error and conjugate all later circular doublet
errors in their respective noiseless real frames. This preserves
the joint law and negates every summand. It handles overlapping
rings and accumulated phase errors within a history. Thus
each preparation total is symmetric. For independent totals
$u_i$, conditioning on their absolute values gives the two-sided
bound $2\exp(-z^2/2)$ at $z=|\sum u_i|/\sqrt{\sum u_i^2}$
by the fair-sign exponential moment bound.

For the rank tests, retain the first phase and remove only its
subsequent change. A closing circulation c and a following
opening average o have independent errors of variance $3m$
at an m-contact ring. Use $w c+(1-w)o$ with the weight in
the [phase plan](PHASE_PLAN.md) for block size d. The angle
error variance per step is

$$
\frac{3m}{9d^2}\left(w^2+(1-w)^2\right)=\frac14 .
$$

The [algebra](SeparateRings.lean) equalizes this variance so
that averaging over the phase errors alone would attenuate
both blocks by the same factor $e^{-t/8}$. The comparison
conditions on the measured electric settings themselves. A
rotation of either circular trace error preserves its law,
even if the settings of adjacent corners are correlated.
The measurements still contain the realized phase errors.
The transfer-only version omits the force when estimating the
rotation. It uses both ends of each signed exchange.

## The spatial correction

Let M be the [full first response](CIRCUITS.md). For each start
apply the same inverse of M to the stacked detector readings by
solving $Mv=y$. Let $x_{na}$ be the column of centred inputs
of type a at all corners of preparation n. For each of the
four pairs $(a,b)$ take the sum of $x_{na}^T v_{nb}$ over
starts and divide by the number of corner records per lag.
The resulting four-vector is linear in y. Write W for these
four rows on the stacked measurements. Its conditional
covariance is $3WW^T$, the same at every lag. The
[spatial reader](spatial.py) uses the full matrix, including
the off-diagonal entries. Apply the mixed tests with the
corresponding two-row covariance. Whiten all four coordinates
before testing the common matrix space. Right multiplication
of the eight-row table by a fixed invertible matrix preserves
its rank.

This correction fixes one spatial calibration using first
moments before selection by duration. It does not impose
zero mixing on measured records. It allows spatial coupling
in that particular inverse. Other spatial changes of basis
are outside this matrix-space test.

## Can spatial mixing hide a failed spectral test?

The [spectrum comparison](SPECTRUM_PLAN.md) uses the calibrated
responses a and b on the diagonal. Their sum is a trace over
the whole sphere divided by the number of corners. In detail,
write U for the stacked inputs after centring over starts and
V for the dual readings at one lag. For any fixed invertible
matrix S, even one mixing all corners and channels, the
substitution

$$
U\mapsto SU,\qquad V\mapsto S^{-T}V
$$

leaves $U^T V$ unchanged on every start. Thus **the sum test
survives all such reciprocal changes of basis**. Each separate
trace also survives if S acts within each channel. Dropping
spatial directions, changing the temporal filter or using
different bases at different lags need separate checks.

Suppose a proposed reading identifies a real lag sequence r
with a stationary autocorrelation, including the real part of
a stationary quantum two-point function. Absolute normalization
is immaterial. On equally spaced observations take any real
weights h. The expected square of the weighted signal gives

$$
0\le \sum_{ij} h_i h_j r_{|i-j|}
  = \sum_t d_t r_t,\qquad
d_0=\sum_i h_i^2,\quad d_t=2\sum_i h_i h_{i+t}\quad(t>0).
$$

The sums use only available indices. Neither the duration of a
step nor a spectral cutoff enters. A **cross** response of a
driven field need not satisfy this inequality. Interpreting
the cross response as the same quiet reading at two times is
the hypothesis being tested. A negative contrast on a finite
design does not exclude stationary models allowing additional
sampling error or a change of preparation.

### Which response should emphasize the higher frequencies?

In the paper the positive spectral weight of the normal
derivative is the value weight multiplied by $q^2=E^2-|p|^2$.
Take one spatial momentum at a time. Require finite positive
normalizations, equal total weights for the pair after
calibration at this momentum, and no folding of frequencies
above the half-cycle per report. With normalized value measure
$\mu$, the normalized slope measure is then
$q^2\mu/\int q^2 d\mu$. The tilt increases with E on the
positive branch. For any decreasing function f of energy,

$$
2\operatorname{Cov}_{\mu}(f,q^2)
=\iint (f(E)-f(E'))(E^2-E'^2)\,d\mu(E)d\mu(E')\le0 .
$$

Hence the value average of f is at least the slope average.
This survives summation over modes with common positive weights.
Apply it to $\cos\theta$ and $(1+\cos\theta)^7$ for angles
$\theta$ between zero and $\pi$. In the second case the
coefficients of $\cos(t\theta)$ for positive t are proportional
to $\binom{14}{7+t}$. The constant terms cancel under equal
normalization. [Lean](SpectralOrder.lean) checks the finite
tilt inequality and the polynomial identity. A failure only
concerns the specified calibration,
sampling and spectral interpretation together.

The [reader](spectrum.py) normalizes each contrast to unit
Euclidean length in lag. With row v on the two diagonal
entries and covariance C for those entries at one lag, the
detector variance is $vCv^T$. The measured phase comparison
conditions on its actual electric readings. The separate
delete-one-start errors recalculate the empirical centring.
They describe sensitivity to the preparation sample. They
do not enter the decision rule.

## What survives a change of time intervals?

Consider two real readings with the same parity under time
reversal. Suppose their two-time correlations are stationary
and invariant under time reversal. Then

$$
K_{ij}(t)=E[X_i(0)X_j(t)]=E[X_i(0)X_j(-t)]=K_{ji}(t).
$$

For quantum readings this uses the real symmetrized correlation.
The first matrix is positive semidefinite. The argument works
at any elapsed times. Averages with common positive weights
and the same selection for both entries preserve symmetry
when each underlying comparison satisfies it. A stopping time
correlated with the readings need not do so.

Allow one fixed invertible matrix at each instrument. Let
$R_t$ denote the resulting measured table, with proposed mean
$P K_t Q$. Each table has the same four-coordinate detector
covariance $C=LL^T$ and the errors at different lags are
independent. Consider the matrix

$$
D=P^{-T}\begin{pmatrix}0&1\\-1&0\end{pmatrix}Q^{-T}.
$$

Its inner product with every mean vanishes by cyclicity of
the trace. When $K_0$ is positive definite, the determinant of
D has the same sign as the determinant of the first mean.
[Lean](Reciprocity.lean) checks both identities after clearing
the denominators. This sign matters. The [rank-three control](test_symmetry.py)
has a common normal of the wrong orientation.

First use the observed sign s of the first determinant. If it
is wrong or the true first mean is singular, the line segment
joining observation and mean meets a singular matrix. The
Frobenius distance to the mean is then at least the observed
smaller singular value. The squared whitened error is at least
this value squared divided by the largest eigenvalue of C.
The former has the chi-square law on four degrees. This also
covers a singular $K_0$.

Otherwise flatten D by rows to d and let
$u=L^T d/\|L^T d\|$. Whiten each measured row by multiplying
on the right by $L^{-T}$ to form T. For the fixed true u the
eight entries of Tu are independent standard normals. Let J
represent twice the determinant and F be $s L^{-1}J L^{-T}$
divided by its operator norm. The orientation gives
$u^T F u\ge0$. For every nonnegative k,

$$
\lambda_{\min}(T^T T-kF)\le u^T(T^T T-kF)u\le \|Tu\|^2.
$$

Maximizing the left side over the [chosen grid](SYMMETRY_PLAN.md)
costs no extra tests. The same true u bounds every term.
Use the eight-degree upper tail without conditioning the
noise on a correct sign. Under the null, rejection requires
either a wrong sign with a large first error or a large
projection onto the fixed true u. The union bound gives
0.001 per instrument. The [calculation](symmetry.py) uses
floating point. A small score leaves the proposed family
unresolved.

The hypothesis concerns the conditional means after pooling.
It allows an arbitrary common time label at each lag. It need
not hold for a driven field, different time parities, separate
mixtures at each corner or a dynamical change of instrument.
