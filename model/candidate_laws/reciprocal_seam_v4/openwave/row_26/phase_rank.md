# When does the phase determine a chord?

**Five distinct pitches determine the change in cell count along the ray.**
Four suffice with one independently calibrated optical comparison. These
counts are sharp for one signed branch with the independent variations
below. Converting cell count to proper length requires a separate standard.

[Phase experiment](phase_area.md) · [Local dispersion](turn_medium.md) ·
[Echo and chord identities](RadarClock.lean)

## 2a · The phase law to test

Suppose the two receivers can compare unwrapped round-trip phases on the
same stationary reciprocal path. Subtract the endpoint and turning phases.
Use a common frequency reference, a uniform blank, and the local branch

\[
 0<k<\pi,\quad x=\cos k,\quad y=\cos\omega=c_0-p+px,\quad
 0<p<c_0\le1,\quad 0<\omega<\pi,\quad v=p\sin k/\sin\omega .
\]

Let \(L\) be the path length in local cells, with blank \(L_0\).
For fixed incident frequency the first variation of the local frequency
\(\mathcal N\omega/\tau+u\), in blank frequency units, gives

\[
 v\,\delta k=-\omega\,\delta\log(\mathcal N/\tau)
 -\delta u-\frac{\delta d+(1-x)\delta p}{\sin\omega},\qquad d=1-c_0 .
\]

Here \(\mathcal N\) is lapse, \(\tau\) proper time per sweep, and \(u\)
an additive frequency offset in the common reference. Call the four
integrals of the variations on the right \(N,U,D,P\), respectively,
using blank cell count and taking the signs outside. Assume additive
propagation phase \(S/2=\int k\,dL\) to first order. The same four
integrals must apply at all pitches. This requires control of scattering,
path selection and frequency-dependent delays. The measured equation is

\[
 p\sin k\,\delta S/2
 =p f(x)\delta L-f(y)N-\sqrt{1-y^2}\,U-D-(1-x)P,
 \qquad f(x)=\arccos(x)\sqrt{1-x^2}.
\]

## Why any five work

Put \(h=-f''\). The [integral identity](turn_medium.md#why-four-are-sufficient-and-three-miss-the-pull)
gives \(h(x)=\int_0^\infty \cosh t/(x+\cosh t)^2\,dt\).
Thus \(h>0,\ h'<0,\ h''>0\) by differentiation on compact subsets
of \(x>-1\), including at 1. Direct differentiation gives
\[
 (1-x^2)^{3/2}h(x)=\arccos x-x\sqrt{1-x^2},\qquad
 (1-x^2)h'=3xh-2,\qquad (1-x^2)h''=5xh'+3h .
\]
The last two identities give \(h(1)=2/3,\ h'(1)=-2/5\) by continuity.

Take the difference of two fits as a function of \(x\). Differentiate
twice and divide by \(-p^2/(1-y^2)^{3/2}\). The affine columns disappear.
Ignoring the signs, the three remaining columns are \(A/p,B,1\), where
\[
 A=(1-y^2)^{3/2}h(x),\qquad B=\arccos y-y\sqrt{1-y^2}.
\]
Since \(B'=-2p\sqrt{1-y^2}<0\), write \(M=A'/B'\). Then
\[
 2pM=-(1-y^2)h'+3pyh,\qquad
 2pM'=-[1-y^2-p^2(1-x^2)]h''+5p(y-px)h'<0 .
\]
Indeed \(y-px=c_0-p>0\) and the bracket is
\(1-c_0^2+2p(c_0-p)(1-x)>0\).
So \(A\) is strictly convex in \(B\). Five zeros of the original
difference would require three zeros here by Rolle's theorem. This forces
the three coefficients to vanish, then the two affine coefficients.
Conversely the four nuisance columns alone interpolate arbitrary data
at four pitches, since the reduced columns \(B,1\) cannot have two
distinct zeros in a nontrivial combination. Thus four readings can hide
any sufficiently small change of length within this class. At a gapless
blank \(d=0\) with \(d\ge0\), compare two admissible right derivatives
with positive \(D\) and take their difference. A two-sided smooth
variation would instead force \(D=0\).

**With an independent \(R=\delta L-N\)** subtract \(f(y)R\) from the
left. The reduced length column is \(A/p-B\). It decreases strictly
because \(M(x)>M(1)=c_0+(1-c_0^2)/(5p)>p\). Four zeros now suffice.
Three readings still allow arbitrary interpolation by
\(\sqrt{1-y^2},1,x\). The lower bounds require free nuisance integrals.
For example if a matched opposite branch cancels \(U\), three such
paired pitches with \(R\) suffice, since \(A/p-B\) is strictly positive
inside. Its limit at \(x=1\) is zero for \(c_0=1\). For \(c_0<1\),
\(B(1)=2\int_{c_0}^1\sqrt{1-t^2}\,dt <
(2/c_0)\int_{c_0}^1t\sqrt{1-t^2}\,dt =
2(1-c_0^2)^{3/2}/(3c_0)<A(1)/p\), with B here viewed as a function
of x. These are exact rank claims
without any uniform precision guarantee for close pitches.

## 2b · The proper-length ambiguity

Take blank length and time units equal to one cell and one sweep.
With independently fixed proper units along the path, the squared
proper chord slope is \(H=2L_0\delta L\). Let \(E_a\) be the slope of
the squared optical half echo on endpoint a's clock, in length units.
With the same blank path, calibrated light speed and endpoint lapse
slope \(n_a\) in the frequency reference, the optical law gives
\[
 E_a=H+2L_0^2 n_a-2L_0 N,\qquad
 R=\frac{E_a-2L_0^2 n_a}{2L_0}.
\]
Using the endpoint itself as frequency reference sets \(n_a=0\)
and shifts the lapse integral consistently. A clock varying independently
of lapse can invalidate this elimination.

Even agreement with the four-pitch law leaves a sharper ambiguity.
Multiply the spacetime metric by \(\exp(2\epsilon b)\), the proper
cell length and sweep duration by \(\exp(\epsilon b)\), and keep the
dimensionless dispersion fixed. For \(b=0\) at every station the
endpoint clocks, optical paths, cell counts, local frequencies and
phases stay unchanged, as in the [travelling-clock control](../row_27/turn_clock.md).
On the shared slot coordinates take \(b=\ell(\ell+1)\), where
\(\ell\) is the sum of coordinates relative to 2. This vanishes on both
marker planes. On either 12 or 23, \(b=t(t-1)\) along a unit-interval
parametrization, so \(H\) changes by \(-L_0^2/3\) per unit perturbation.
The [hidden Laplacian](RadarClock.lean) is \(30+12\sqrt5\).
Only an independent link from those cells to proper lengths, or a
constraint excluding such drift, lets the phase result replace a proper
chord measurement.
