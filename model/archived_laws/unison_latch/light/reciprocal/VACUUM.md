# How much entropy does the opening detector see?

**The six angular readings cannot carry the full vacuum entropy
response of a Maxwell ball under the direct measurement assumptions
below.** Their entropy slope is at most three fifths of the
conformal modular energy slope. This is a constraint on the
decoder. It gives a quantitative test for a missing contribution
without having to resolve a small gravitational deflection.

[Actual Latch readings](SKY_FLUX.md) · [Field and aperture](BEAM.md) ·
[Calculation](beam.py) · [Checks](test_sky_flux.py) · [Finite algebra](Beam.lean)

The [general exposure calculation](APERTURE.md) shows which part
of the gap persists when the time weights change. The
[two-offer comparison](OFFERS.md) checks the additional noise
needed for a second reading in one window.

## 2a · A variation the detector can describe

The first opening has the reference output law $P_0=N(0,3I_6)$
in the ideal Latch calibration. A later active opening conditional
on its past has law $P_m=N(m,3I_6)$, with $m$ computed from
that history. A comparison that hides which preparation was
used and transfers probability $\epsilon$ from the first to
the second has output entropy derivative

$$
 s_{\rm meter}=-\int(P_m-P_0)\log P_0=\frac{|m|^2}{6}.
$$

This is also the expected one-step log ratio in the opening
test under the calibrated prediction. The formula is independent
of the offset convention for differential entropy. Shifting the
mean alone at fixed covariance would give zero entropy change.
The mixture is a proposed comparison of conditional output laws.
A single delivered history supplies a draw and the prediction,
not a measured ensemble of independently repeated mixtures.

## Calibrate the noise before identifying the modular weight

Assume the four-dimensional free Maxwell field in flat space
with energy $(E^2+B^2)/2$, light speed one and action unit $\hbar$.
Use the field-strength observables on the ball. The proposed
detector measures all six components smeared at the same instant
with $q(x)=W(x)/C$ on the ball and zero outside, then adds
independent classical apparatus noise. The predicted mean is
$M=a\sqrt{2/3}(p,-b)$ when $m=(p,b)$. The overall sign on the
magnetic channels has no effect on a variance.

The averaged components commute. The mixed electric and magnetic
bracket contains $\int q\,\partial_i q=0$ and the like brackets
vanish. The equal-time transverse vacuum covariance in wave
number space is $\hbar |k|(I-\hat k\hat k^t)/2$ with measure
$d^3k/(2\pi)^3$. It follows by taking the two normalized transverse
oscillators with frequency $|k|$ and vacuum momentum variance
$\hbar |k|/2$. Parity cancels the mixed covariance. The angular
mean of the projector is $2I/3$.

The radial Fourier transform is $\widehat q(k)=15j_2(z)/z^2$,
$z=|k|L$. Thus the vacuum variance of each component is

$$
 V_0=\frac{\hbar}{6\pi^2}\int_0^\infty k^3|\widehat q(k)|^2\,dk
    =\frac{25\hbar}{8\pi^2L^4}.
$$

To see the last equality, differentiate
$j_\ell^2+j_{\ell+1}^2$ using the spherical Bessel recurrences.
The result is $2\ell j_\ell^2/z-2(\ell+2)j_{\ell+1}^2/z$.
Integrating first at $\ell=0$ then at 1 gives
$\int_0^\infty j_1^2\,dz/z=1/4$ and
$\int_0^\infty j_2^2\,dz/z=1/12$.
The observed variance **in field units** is $2a^2$.
Independent added noise therefore requires $2a^2\ge V_0$.

## One missing part of the first law

Take a vacuum reference and mix in a coherent Maxwell preparation
with the measured mean. Assume the [conformal ball modular generator](https://arxiv.org/abs/1102.0440)
on the chosen algebra with no additional boundary contribution.
Its vacuum-subtracted energy derivative is $2\pi K/\hbar$, with
$K$ the classical weighted Maxwell energy of the displacement.
Use the [energy bound](BEAM.md) and the measured noise scale,

$$
 s_{\rm mod}=\frac{2\pi K}{\hbar}
 \ \ge\ \frac{2\pi C a^2}{3\hbar}|m|^2
 \ \ge\ \frac{5}{18}|m|^2.
$$

Consequently $s_{\rm mod}-s_{\rm meter}\ge |m|^2/9$.
The single-window ratio $5/3$ is sharp for nonzero signal,
zero added noise and constant field on the ball. A smooth
finite-energy extension at that cut exists. For each constant
vector $F$ take the curl of a cutoff times $(F\times x)/2$,
with the cutoff one near the ball. These initial data obey the
two divergence constraints. The [quadratic continuation](BEAM.md)
instead raises the minimum ratio by a further factor $49/40$.

Calling $s_{\rm mod}$ a regional entropy derivative also requires
the entanglement first law for that variation. In a faithful
finite model this follows by differentiation. In a local continuum
formulation use the vacuum-subtracted entropy difference defined
by modular energy minus relative entropy. If the coherent
restriction $\sigma$ has finite relative entropy to the vacuum
$\rho$, put $\rho_\epsilon=(1-\epsilon)\rho+\epsilon\sigma$.
The mixture identity for relative entropy gives

$$
 0\le D(\rho_\epsilon\Vert\rho)/\epsilon
 \le D(\sigma\Vert\rho)-D(\sigma\Vert\rho_\epsilon)\to0
$$

by lower semicontinuity. This statement needs no finite bare
vacuum entropy. A coherent amplitude variation and a mixture
variation are different experiments. For a coherent displacement
alone the covariance stays unchanged.

These assumptions leave open the [Maxwell boundary algebra](https://arxiv.org/abs/1512.06182),
physical gain and identification of Latch's first opening with
a vacuum. Additional independent apparatus noise only strengthens
the inequality. Squeezed references, a different instrument or
a different material entropy require their own argument.
Adding the predicted gap to the meter entropy by definition
would not establish [fixed-volume stationarity](https://arxiv.org/abs/1505.04753).

## A further check across writes

A sequence of vacuum windows at the same spatial origin is
more restrictive. With centres separated by $\Delta>2L$,
the smears commute since the massless commutator in 3+1
dimensions and its derivatives are supported on the null cone.
The vacuum readings are correlated. Fourier transform the
aperture $k(s)$ in [the optical calculation](BEAM.md). The
return to the time representation uses the real part of
$\int_0^\infty z^3 e^{-(\delta-i u)z}dz$ as $\delta\downarrow0$,
which gives $6/u^4$ away from zero. Each component has covariance

$$
 V(\Delta)=\frac{\hbar}{\pi^2}
  \iint \frac{k(s)k(t)}{(\Delta+s-t)^4}\,ds\,dt
  >\frac{\hbar}{\pi^2\Delta^4}.
$$

A fixed vacuum series with independent noise at each write
cannot have exactly the white innovations of the calibrated
repair. The following construction shows what one can achieve
with a supplied correlated detector.

Take $\hbar=1$ and unit interval. For any length form the
vacuum matrix $V$ with the above entries and diagonal $V_0$.
When $L<1/2$, the sum of off-diagonal absolute values in
each row is bounded by $2\pi^2/[90(1-2L)^4]$. Indeed each
denominator has fourth root at least $j(1-2L)$ at lag $j$.
Choose $2a^2$ equal to this bound plus $V_0$. Then
$N=2a^2 I-V$ is positive semidefinite by diagonal dominance.
For $L=1/4$ the [64-window calculation](beam.json) gives
$V_0=81.05695$, $V(1)=0.12305$, $a^2=42.28307$ and least
eigenvalue of $N$ above 3.24. The chosen gain is sufficient,
with no fit to the outcome values.

Add an independent Gaussian apparatus vector of covariance
$N$ to each component's joint vacuum readings, with independent
copies for the six components. After conversion back to meter
units the joint noise is exactly independent with variance 3.
A prescribed smooth coherent displacement gives the same
covariance. For feedback, read these innovations sequentially
and add each predicted mean from the previous journal. The
next innovation remains independent of that recorded past
provided only the sums are available and any other input
draws are independent of the detector and field. This gives
a quantum measurement representation with classical control
of the six opening channels. It does not equate the conditional
quantum field after an earlier measurement with a fresh coherent
state. In particular the single-window entropy calculation needs
a separately specified reference and preparation.

The mechanism of whitening, the classical drive and the common
clock are supplied. An entirely classical Gaussian device still
works. The conditional representation demonstrates neither
quantum necessity nor gravitational backreaction on the repair.
