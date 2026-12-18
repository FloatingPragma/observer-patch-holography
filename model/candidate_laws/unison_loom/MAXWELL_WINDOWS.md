# Can a 3+1D quantum field predict these readings?

**2a · Yes for a finite menu with a supplied drive and detector.**
For each of the [eight settled Loom histories](manifest.json) take
two electric measurements in each of sixteen angular modes per
active write. Given the repair contrasts and transfers, one coherent
free Maxwell model approximates the full joint law of these 13,440
numbers. For any event the absolute probability error is at most
**0.00811** under the stated Gaussian calibration. The measured
values pass a joint residual test with a [discrepancy in one
band](MAXWELL.md#step-1--predict-a-second-instrument).

**2b · The observers cannot choose the geometry at this resolution.**
In the two quantum models tested, even with the drive given exactly,
the probability of any decision on this menu changes by less than
0.00066 between the flat chart and log growth 0.0001 per active
write. This is a power bound on a particular comparison. It leaves
other clock and ranging measurements available.

[Plan](MAXWELL_PLAN.md) · [Window calculation](maxwell_windows.py)
· [Scores](maxwell_windows.json) · [Checks](test_maxwell_sky.py)
· [Observer and field](MAXWELL.md) · [Earlier surface model](QUANTUM_SURFACE.md)

## Which experimental facts enter?

**1 · Same law and preparation.** Use the two [receiver copies](manifest.json)
at homes 0 and 79 or 319. Home of origin and write identify a
measurement. Conditional on opening differences and ordered load
changes, Loom's [specified instrument](BALANCE.md) supplies
independent Gaussian errors of variance 3 on each orthonormal
electric coefficient, at both opening and closing. These errors
have no effect on repair. Its conditional mean has two readings.

* For the first 24 writes of a history or until it settles, use the
  [independent prediction](READER.md) from the differences, the
  transaction words and the declared Loom dynamics. Recompute
  the loop term. No electric average, closing, loop report, sign
  outcome or hidden link enters the prediction.
* For the full duration, replace the unknown loop mean with the
  measured quadrature. Include its accumulated covariance in the
  difference. This tests the conditional model with noisy witnesses.
  It avoids trusting a long nonlinear replay. The probability bound
  below is for the ideal equations at these durations.

The conditional drive supplies the radiation mean, including the
nonlinear computation in the first comparison. No parameter of it
is fitted to the electric targets. Only the noise of the incoming
radiation is changed in the quantum reading. The conditional model
does not predict the preparation or the drive itself.

## A quantum measurement model

Use the positive-frequency Maxwell representation of the
[spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1554),
**thm:sky-maxwell**, as the proposed effective theory. The two
polarizations of the incoming plane waves give the radial spectral
weight \(k^3 dk\) for electric amplitudes. Equivalently, take
bosonic modes with one-particle space given by transverse angular
vectors square integrable in angular mean and positive frequency
dk. Use the field \(a(f)+a^\dagger(f)\) with
\(f(n,k)=c\,W_j(n)k^{3/2}\widehat w(k)\) for angular vector
harmonic \(W_j\) and real temporal aperture w. Here c is a common
unit conversion. The vacuum covariance is the real inner product,
the commutator twice i times the imaginary part. Different angular
modes are orthogonal. The spacetime field is the plane sum in
[MAXWELL.md](MAXWELL.md#step-3--a-field-about-the-observer).

Take the mean profile of each angular mode to follow its predicted
opening and closing values. Join successive plateaus by either
[specified ramp](MAXWELL.md#step-5--play-the-past-light-cone).
A coherent displacement exists. For a real profile p of compact
support with zero integral and first moment, use a displacement
proportional to \(\widehat p(k)/k^{3/2}\) at positive frequencies,
with the Fourier normalization fixed by the desired mean.
At zero, the squared integrand is \(O(k)\). At high frequencies
piecewise linear continuous profiles suffice. To obtain the two
moment conditions, take the profile back to zero after the last
aperture and add two compact pulses of unit integral with different
centres there. Their two moment columns are independent. These
unmeasured extensions never enter the replay. Displacement adds
a scalar to each field test by the canonical commutation relations
and leaves its covariance unchanged. This is a conditional history
description. No mechanism preparing that radiation during repair
has been inferred.

## What the detector averages

Use the [hand calibration](MODULAR_CLOCK.md) \(\delta=0.478189\)
and optical chart \(T(t)=\delta(1-e^{-gt})/g\), with the continuous
limit at g = 0. Write i starts at label \(i-1\). Centre its opening
and closing windows at \(T(i-3/4)\) and \(T(i-1/4)\).
Use a cubic spline, the density of four summed centred uniforms of
width \(w=\delta/24\) each. It integrates to one and extends \(2w\)
to either side. Each window lies inside its assigned plateau
throughout all eight histories in both charts. This width, the
placement and the identification with incoming conformal amplitudes
are detector assumptions. Both ramps give identical mean readings.

The separated windows commute. Indeed, for positive regulator
\(\epsilon\),
\[
 \int_0^\infty k^3 e^{-\epsilon k-ikx}dk=6/(\epsilon+ix)^4 .
\]
On disjoint supports its limit is real. The cubic spline has finite
vacuum variance and can be approximated in this norm by smoothing
within the gap. Thus all the reports in this menu have a joint
Gaussian law. Overlapping tests could sense a commutator.

In units of w, define
\[
 I=\int_0^\infty u^3\operatorname{sinc}^8(u/2)du
   =(1296\log3-1920\log2)/24=3.873289\ldots
\]
where sinc is sine divided by its argument. Expand
\((2\sin(u/2))^8/u^5\) in cosines and integrate by parts four
times. The constant terms cancel, leaving cosine differences
divided by u whose integrals give log ratios. A separate numerical
integration checks the value. Choose \(c^2=3w^4/I\) to match the
declared single-reading variance. This assigns the whole error
budget to field fluctuations. It leaves no independently measured
action or electronic noise fraction.

Let U be the sum of eight independent centred unit-width uniforms,
the difference of two spline offsets. At separation D in units of
w, the normalized covariance for the same angular mode is
\[
 K(D)={6\over I}E[(D+U)^{-4}].
\]
The implementation sums even moments through order 36. The tests
also integrate against the eight-box density. Under the model this
correlation is strictly positive. The native calibrated Loom
errors are independent. Exact equality fails even though a small
finite error is possible. A classical correlated Gaussian detector
can also reproduce this commuting menu exactly.

## A bound for every decision on the menu

The separation at j half-periods is at least 11j on both charts
since \(12e^{-0.0001\cdot165}>11\). In the inverse power series
odd moments vanish and \(E U^{2k}\le 4^{2k}/24\) for \(k\ge1\)
by \(E U^2=2/3\) and \(|U|\le4\). For exponent p put
\(b_p=1+((11/7)^p-1)/24\). Thus \(K(D)\le B/j^4\) with
\(B=6b_4/(3.8\cdot11^4)\). For the covariance \(I_N+A\)
in detector standard deviations, \(N=13440\),
\[
 \|A\|_{\rm op}\le 2B(4/3)=\rho,\qquad
 \|A\|_F^2\le 2NB^2(8/7).
\]
The two simple series bounds follow by integrating the decreasing
tails. For \(|x|\le\rho<1\),
\(x-\log(1+x)\le x^2/(2(1-\rho)^2)\). The Gaussian relative
entropy and Pinsker inequality give total variation at most
\(\|A\|_F/(\sqrt8(1-\rho))<0.00811\). Matching conditional
means lets this argument cover every fixed drive at the observed
durations. The same bound applies after deterministic processing,
including selecting a location in the viewer from the reports.
It supplies no independent field measurement there.

**Flat or expanding?** Comparing the two quantum models, the two
separations differ by at most \(0.198j\) since
\(12(1-e^{-0.0165})<0.198\). Apply the same moment bound to the
derivative of K. Each covariance entry changes by at most
\(24(0.198)b_5/(3.8\cdot11^5 j^4)\). Use this coefficient in
the Frobenius estimate and divide by \(1-\rho\) to whiten with
the flat covariance. Bounding the operator norm by this Frobenius
bound gives total variation at most **0.000655**. Direct
diagonalization gives relative entropy \(3.18\times10^{-8}\)
nats and the tighter numerical bound 0.000127. For equal prior
odds the analytic upper bound on correct classification is 50.033%.
The calculation fixes the same drive in the supplied conformal
amplitude units. Independent proper gain or timing could change
the question.

## What the receivers actually get

| Comparison | Scalar readings | Flat squared error | Slow expansion | Upper tails |
|---|---:|---:|---:|---:|
| First 24 or fewer, drive from contrasts and transactions | 4,896 | 4,827.138 | 4,827.138 | 0.756 |
| Same on L2 | 3,072 | 3,148.950 | 3,148.950 | 0.163 |
| Loop witnesses with their errors, full durations | 13,440 | 13,502.493 | 13,502.494 | 0.350 |
| Same on L2 | 11,584 | 11,790.257 | 11,790.259 | 0.088 |

The short test uses the full covariance of its windows. The longer
one adds the covariance of cumulative loop errors to it. The tests
overlap. On the short comparison the native independent model gives
4,827.148 and deleting the ring force gives 6,119.79. The quantum
log likelihood advantage over independent errors is only 0.005
nats. The support is for a driven signal. Classical errors suffice.

For the gradient modes alone, subtract the conditional mean given
by end loads. The 3,360 within-write products in variance units
average −0.01423, with standard deviation of the mean 0.01725
under independent errors. The flat window prediction is 0.0000783.
The sign is unresolved. Repeating this comparison with different
window widths at independently fixed gain could distinguish
instruments. Doubling the width would divide the quantum variance
by sixteen on a constant profile with sufficiently separated windows.
A change in the nominal resolution in software would not implement
that comparison.

The [raw quiet-current test](SKY_CURRENT.md) remains an exclusion
of its proposed identification. This construction uses driven
coherent means and averages derivatives of currents. The two
independent patch currents, their commutator, the optical calibration
and the source of gravitational focusing remain open on Loom.
