# How much quantum noise fits the incoming reports?

**2a · A conditional quantum description of the measured electric
increments is possible.** With the specified apertures and
normalization the unscaled quantum current predicts far more
fluctuation than the meters record. A small action fits. A
classical Gaussian current gives the identical joint law on these
commuting apertures. No noncommuting comparison or independent
gain calibration follows from this fit.

[Incoming field](HORIZON.md) · [Noise reader](null_current.py) ·
[Likelihoods](null_current.json) · [Independent integrals](test_null_current.py)
· [Existing angular oscillator test](THERMAL.md)

## Specify the quantum alternative

**1 · Preparation and 2b · consensus.** Keep the same hand, zero
meter feedback and eight delivered [Spindle histories](manifest.json).
Use the shared electric record once. Conditional on the recorded
settings, transfers and duration, model the incoming derivative
as a classical displacement of a Gaussian free current. Keep
loop errors independent of the field fluctuations. This model
tests the electric measurements. It supplies neither a joint
quantum dynamics of the force and hand nor a derivation of the
repair law.

Take the [half-line currents of the spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1540)
with one independent angular channel per real harmonic, orthonormal
in $d\Omega/(4\pi)$. The ordered kernel at delays $z,z'$ is
$-\lambda/(z-z'+i0)^2$. In the positive-rate chart set $z=e^{-Kv}$,
$j(v)=Kz J(z)$. At distinct times this gives

$$
-\lambda\,\frac{K^2}{4\sinh^2(K(v-v')/2)} .
$$

At $K=0$ use the flat current. The choice of the positive-frequency
orientation does not affect these symmetrized measurements.
Use pulse $w(s)=30s^2(1-s)^2$ on each unit interval and test
$f(s)=21s^2(1-s)^2$. Then $\int f w=1$. The displaced mean
$w I_i$ gives expected aperture reading $I_i$. This identification
requires the pulse convention. A meter integrating an unsmoothed
quantum current with abrupt edges would need its own regulator.

The apertures have disjoint interiors and vanish with their first
derivatives at the endpoints. The commutator, supported by a
derivative of the delta distribution, vanishes between them.
Their cumulative sums commute too. Add independent calibrated
electric pointer errors. Repeated readings of a sum share its
field fluctuations. A cancelling meter difference sees only
pointer noise.

**Normalization.** The unit coefficient $\lambda=1$ refers to the
paper's current. A canonically normalized radial wave in two
spacetime dimensions gives the comparison $1/(4\pi)$. For the bulk
convention $\phi=2Km\int J\,d\nu$ the short proper time singularity
at the centre has coefficient $4\lambda$, extending the same
covariance to the whole sky including the unmeasured monopole.
Matching the free four-dimensional scalar convention
$\kappa/(4\pi^2)$ would give $\lambda=\kappa/(16\pi^2)$.
Compare actions 1 and $1/256$. These normalizations and the
higher angular modes are supplied. Neither action is forced by
the electric records or identified with a physical charge.

## Compute the covariance

For unit coefficient the aperture autocorrelation on $0\le s\le1$
is $B(s)=0.7(1-s)^5(1+5s+9s^2+5s^3+s^4)$. With
$g(s)=K^2/(4\sinh^2(Ks/2))$, use

$$
C_0=\frac{49}{8}+2\int_0^1B(s)(s^{-2}-g(s))\,ds,\qquad
C_d=-\int_0^1 B(s)[g(d+s)+g(d-s)]\,ds,\quad d\ge1 .
$$

The flat diagonal follows by integrating the logarithmic kernel
twice by parts, $2\int_0^1 B''(s)\log s\,ds=49/8$.
The [second calculation](test_null_current.py) integrates the
thermal correction in frequency and both apertures separately
off the diagonal. At the hand rate the first three entries are
6.48017, −0.40891 and −0.01527. Use a Toeplitz covariance in
each harmonic and independent preparations on different spheres.

## What do the measurements allow?

Use two overlapping comparisons.

* **First 24 writes or stop.** The [conditional forecast](THERMAL.md)
  computes the displacement from recorded pulse settings and
  transactions. No measured loop outcomes enter that forecast.
  Combine paired electric reports only inside this window.
* **Full active history.** Use $J-hkG$ from the actual loop meter
  and account for its noise. This is a residual test of the
  balance equation with unknown force means.

Difference the averaged electric measurements, keeping the first
reading relative to zero. The invertible difference gives pointer
covariance $D\operatorname{diag}(v)D^\top$. In the full contrast
also add $\sigma^2\,\mathrm{Id}$. Call this covariance $V$.
For generalized eigenvectors $C Q=V Q\operatorname{diag}(a)$,
$Q^\top VQ=\mathrm{Id}$, the squared residual for difference
vector $b$ is $\sum_i (Q^\top b)_i^2/(1+\lambda a_i)$.
Include $\sum_i\log(1+\lambda a_i)$ in the likelihood comparison.
Invert the lower 0.025 chi-square tail for a one-sided upper
limit separately for each fixed clock and window.

| Hand rate | Components | Upper limit on $\lambda$ | Log gain at 1 | At $1/(16\pi^2)$ | At $1/(256\cdot16\pi^2)$ |
|---|---:|---:|---:|---:|---:|
| First window | 1,224 | 0.00935 | −631.2 | −26.5 | +0.041 |
| Full contrast | 3,360 | 0.00944 | −1,362.2 | −6.70 | −0.004 |

Gains are relative to zero extra noise. The upper limits use a
single total statistic. The likelihoods can be sensitive to
particular directions even when the total passes. Flat, slow and
independent noise controls give similarly small gains at the
smallest action. The reports do not prefer a curvature, or even
require these extra fluctuations.

For a stronger uniform guarantee, compare the entire conditional
electric outcome law at fixed true means with the zero-noise
alternative, retaining pointer errors in both. In each block use
the eigenvalues of the cumulative current covariance whitened by
the pointer covariance alone. For a relative variance increment
$x$ the squared Gaussian affinity is $\sqrt{1+x}/(1+x/2)$.
Total variation is bounded by the square root of one minus the
product of these factors. At the hand rate the bound is 0.670
for the smallest tested action. It drops to 0.01 for
$\lambda\le 2.284\,10^{-7}$ to the displayed precision. A good
fit to these records therefore gives a much weaker assurance than
agreement for every possible electric decision on this menu.

## Replay from the repository root

Use the repository Python environment with NumPy, SciPy and pytest.
The readers use the checked-in packets. They do not run a simulator.

~~~sh
for reader in boundary shell_wave memory_range incoming horizon outgoing null_current
do
  python -m model.candidate_laws.unison_spindle.$reader
done
python -m pytest -q model/candidate_laws/unison_spindle/test_{boundary,horizon,outgoing,null_current}.py
~~~

The [angular oscillator](THERMAL.md) and the incoming current
are different descriptions of overlapping reports. Combining
their noise or counting them as two independently detected
holographic channels would require a further joint measurement.
The [common clock test](CURRENT_CLOCK.md) checks one proposed
identification against the oscillator commutator and the sealed
delivery times.
