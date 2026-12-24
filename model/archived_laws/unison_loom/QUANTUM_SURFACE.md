# How far can Loom's measurements be read as a quantum field?

**2a · Observer measurements.** There is a constructive answer for a
finite menu. On two complete angular bands a driven quantum field
reproduces the joint report probabilities to a stated tolerance.
It needs a nonlinear input calculated from Loom, and the independent
probe version needs a small action. The observations do not force
a nonzero action. There is a separate obstruction to exact equality
under the original independent detector calibration.

[Fields and plots](SURFACE.md) · [Forecast](surface_forecast.py) ·
[Scores](surface_forecast.json) · [Bounds](quantum_surface.py) ·
[Numbers](quantum_surface.json) · [Independent checks](test_surface.py)
· [Quantum hands and opening obstruction](QUANTUM_CHECK.md)

## What is being described

**1 · Repair and 2b · agreement.** Use all eight [Loom settlements](manifest.json)
and the two receivers on each. Condition on the public contrasts and
transactions. No detector means or quantum states are in the delivered
records. Keep opening electric *averages*, the magnetic loop combination
and closing electric reports, each projected to the eight central
[transverse modes](SURFACE.md). There are 420 active origin writes
across the runs and 10,080 real reports in this menu. Time coordinates
below count these writes separately in each history.

Use the [screen paper's mode construction](../../../paper/screen_microphysics_and_observer_synchronization.tex)
around **cor:regular-gaussian**, with the [gauge normalization](QUANTUM_CHECK.md).
One pair of operators per mode satisfies
\([X,P]=6i\kappa\) in reported units. Different modes commute.
Let k be the measured-layout singular value and \(h=1/3\).
One step with external magnetization m and current J is
\[
 g=kX+m,\quad P'=P+J-hk g,\quad X'=X+hP'.
\]
The mean starts at \(X_0\) given by the first projected contrast,
\(P_0=0\). Use the displaced minimum-uncertainty Gaussian of the
invariant quadratic form, with covariance
\[
 \kappa Q=\frac{3\kappa}{k\sqrt{1-h^2k^2/4}}
 \begin{pmatrix}1 & hk^2/2\\hk^2/2& k^2\end{pmatrix}.
\]
The determinant of Q is nine. The source-free step preserves it.

**Continuous coordinates.** Expand X and P in the real harmonics
of degrees 1 and 2 at any unit direction. This gives smooth operators
on the angular sphere with the commutator projected to these bands.
For \(\theta=2\arcsin(hk/2)\), supply an impulse \(J-hkm\) in P and
evolve for h with generator
\[
 \frac{\theta}{2\sin\theta}
 \left[P^2+k^2X^2-\frac{hk^2}{2}(XP+PX)\right]
\]
in units of the commutator \(6\kappa\). Exponentiating its linear
equations gives the matrix
\(\left(\begin{smallmatrix}1-h^2k^2&h\\-hk^2&1\end{smallmatrix}\right)\).
This interpolates every step exactly between probes. It defines a
band-limited 2+1D description. The interpolation and unmeasured
higher modes are not determined by these records. A [local relativistic extension](RELATIVITY.md)
reproduces the sampled evolution and statistics of these bands.
The global projections alone cannot test local commutators.
A modular clock and convergence under refinement need further
hypotheses.

## Where the drive comes from

The [receiver](READER.md) computes a conditional nonlinear loop
mean \(\bar g_t\) using signed opening differences, ordered transfers
and the chosen port matrices and action. No loop reading, electric
average, closing value, sign outcome or random seed enters. Starting
from \(x_0,p_0\), advance the **means** by the impulse equation with
\(\bar g_t\) and set
\[
 m_t=\bar g_t-kx_t.
\]
Thus the quantum model inherits the complete nonlinear conditional
mean. It describes fluctuations and observations given that drive.
This choice retains a classical calculation on the full network.
It supplies neither new dynamics for m nor a derivation of quantum
dynamics from the repair. Forcing m to zero is a direct control.

For the [24-write comparison](surface_forecast.json), each run
contributes its first 24 writes or stops sooner. The numerical
limit avoids extrapolating a sensitive nonlinear replay. Compute m
before comparing the three withheld reports. Results are conditional
Gaussian log scores in nats relative to the native mean and noise.
No parameter is fitted to those outcomes.

| Comparison | L2, 2,304 reports | L2 without longest, 1,728 | All, 3,672 |
|---|---:|---:|---:|
| Independent probes, κ = 0.000109 | −0.044 | −0.040 | −0.0014 |
| Independent probes, κ = 1 | −582.84 | −444.35 | −1,240.51 |
| Remove m, classical limit | −794.74 | −551.30 | −1,387.05 |

For all 3,672 reports the small-action discrepancy is 3,649.80
with nominal upper tail 0.599. With unit action it is only 2,042.35.
The latter predicts too much fluctuation. The small-action result
also agrees with the classical limit. The likelihood includes the
covariance determinant as well as the squared residual.

## Why disturbances count

Probe P, then \(kX+m\), then the closing P. Each Gaussian probe
has an independent pointer with variance \(D_i\) where
\(D=(1,\alpha,1)/s\) in each write. A minimum-uncertainty pointer
on P kicks X with standard deviation \(3\kappa/\sqrt{D_i}\). On
the magnetic reading it kicks P with standard deviation
\(3\kappa k/\sqrt{D_i}\). Use the displaced X after the opening
kick for the magnetic measurement and subsequent force. The closing
P probe commutes with the free drift in X. All initial and probe
states are Gaussian. Linear canonical evolution and commuting
output pointers give the same joint output law as propagation
of the Gaussian symmetrized covariances. This classical calculation
is also a competing account of the measured statistics.

For a test that works over **all writes**, let U stack the strictly
lower triangular and inclusive lower triangular matrices of ones.
Stack opening and closing records and subtract \(U(J-hkG)\), where
G is now the actual magnetic report. In this residual the unknown
m cancels. With \(V=(I+\alpha h^2k^2 UU^T)/s\), the covariance is
\[
 V+\kappa Q_{PP}\mathbf1\mathbf1^T+
 \frac{9\kappa^2 k^2s}{\alpha}UU^T .
\]
The first addition is initial momentum uncertainty. The second is
backaction from magnetic probes. Electric-probe kicks enter the
measured magnetic signal and its effect on P together, so they cancel.
Take the weighted mean in direction \(V^{-1}\mathbf1\), normalized
to weights summing to one. Divide its square by its predicted variance
and sum across the 64 independent mode histories. Under the stated
model this is chi-squared with 64 degrees of freedom. At zero and unit
action the observed values are 50.72 and 2.32. Inversion at the lower
5% quantile gives **κ ≤ 0.01423** as a one-sided 95% upper limit on
this model. The [opening-only test](QUANTUM_CHECK.md) covers a
different mode set and overlaps these data. Unit action is a diagnostic,
with no SI or Planck-scale identification.

## A finite error bound for every test of this menu

Whiten by the native detector errors. For a run and one mode let u
be the linear map from two standard initial amplitudes, scaled by
the Cholesky factor of Q, to all outputs. Let v be the map from
successive standard pointer kicks at unit action. The
[calculation](quantum_surface.py) constructs them in order. With
\(A=uu^T,\ B=vv^T\), the output covariance is
\(I+D_\kappa,\ D_\kappa=\kappa A+\kappa^2 B\). Means agree for
every fixed history of the drive. The divergence from the native
Gaussian is at most \(\|D_\kappa\|_F^2/4\), by applying
\(x-\ln(1+x)\le x^2/2\) to every eigenvalue. Sum over independent
blocks and apply Pinsker's inequality.

At **κ = 0.000109**, selected by this bound using layouts, durations
and detector calibration alone, the joint total variation distance
is at most **0.04977** for the 10,080 reports together. Thus any event
defined on this finite menu has probabilities differing by at most
that amount, conditional on the design. This is an ideal-equation
bound for the eight observed durations. The residual comparison above
uses the actual long records without trusting a long numerical replay.
Taking κ still smaller can reduce this distance arbitrarily. The
bound cannot serve as a positive measurement of κ.

## What if the total noise budget can be split?

There is even an exact finite equivalence with a changed instrument.
Halve each pointer variance and add independent classical electronics
with time correlations fixed before the readings. In whitened units
its covariance must be
\[
 I/2-\kappa A-2\kappa^2 B .
\]
At κ = 0.001021 the Frobenius norm of the subtracted part is below
0.500 for every block, and the [direct eigenvalue check](test_surface.py)
gives a minimum remaining eigenvalue above 0.14. Draw the electronics
for the maximum horizon on each layout, 25 or 165 writes, and use
prefixes for earlier stops. Causality of the response maps makes
the prefix covariances agree. Total covariance is exactly I and
means are unchanged. This construction deliberately balances noise.
It is a supplied alternative detector, with no evidence that Loom
uses it. Equality concerns these conditional report distributions
only. Other preparations, longer runs or tests of the meter itself
can distinguish the constructions.

Under **independent additive errors with the original variance** the
[opening obstruction](QUANTUM_CHECK.md) precludes exact equality
for a canonical momentum at any positive action and finite conjugate
variance. That result leaves other instruments and compact variables
open. A useful next measurement would independently calibrate probe
disturbance, then change magnetic resolution at fixed signal and
test the predicted inverse-variance contribution to later electric
reports. Loom's passive measurement errors do not feed back into
its dynamics.
