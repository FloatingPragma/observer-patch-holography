# What can neighbouring loops recover?

The 45 owners around face 0 can recover much of the missing phase information
of a swap. Their instruments wind the stock around a face, return it to its
owner and read odd exchange parity. All outcomes are kept. No instrument
here returns an assumed real-valued phase.

[Counts and prediction](readings.json) · [Acquisition](measure.py) ·
[Phase lift](lift.py) · [Independent checks](test_aperture.py) ·
[Ten alternatives](../../README.md)

Use the same fully enrolled Level 4 sphere, seed 2026120113, release
20261203-electric-seams-v1, manifest SHA-256
`dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`.
Use the declared c2–c5 comparison with $\kappa=18$, the two radiation
minima and the symmetric sum over colours. These are commissioned
simulations. One appointment allows a finite string of booked full
swaps before the next field step.

## A finite comparison

Start with $L_0$ and its partner after exchange on 0–1024 ($q=1$)
or 512–768 ($q=4$). The other eight rim links follow by rotation.
Measure how much of a unit coherence between these alternatives can be
reconstructed in the span of the chosen parity readers. The score below
is the squared projection, one for full recovery. On the uniform ten-word
reference each pair has weight $1/5$. Use separate preparations for
different settings.

| Faces read | Lower bound for 1 | Lower bound for 4 | Ideal real phases, 4 |
|---:|---:|---:|---:|
| None | 0.99517311 | 0.92560221 | 0.92560879 |
| Centre | 0.99759532 | 0.95757067 | 0.96236713 |
| Through one neighbour step | 0.99932338 | 0.97904091 | 0.98951819 |
| Through two steps | 0.99963128 | 0.98191474 | 0.99448347 |

Temporarily park the other rim stocks off the chosen face, carry the first
endpoint around it and undo the staging. Each forward setting uses at
most 24 swaps. All six colour permutations return in both alternatives.
The two flux writes differ by $q$ times the oriented boundary, since the
two possible carriers differ by $q$ thirds. This works even when one
carrier is a vacancy. Measure the original odd projector after the
tour. Include the reversed tour and the idle setting.

Let $X$ be the transverse phase of the unit edge transfer, $Y_f=\Phi_f/\kappa$
the face phase and $b_i=0,Y_f,-Y_f$ the chosen signed phase. The
[displacement rule](../../../../../row_31/loop_phase/README.md)
and equal-slot commutation give two directly checkable averages.

* On opposite coherent minimum pairs, subtract the lower odd probability
  from the higher. The response is $r_i=\langle\cos(q(X+b_i))\rangle$.
  Copying the word removes the contrast.
* To measure $G_{ij}$, prepare the second arm by the actual exchange
  of the first, retaining its entire electric write. This removes $X$.
  Follow tour $i$ with the inverse of $j$. One minus twice the odd
  probability is $\langle\cos(q(b_i-b_j))\rangle$.

Thus $G$ is the real Gram matrix of $e^{-iqb_i}$ and $r$ its correlations
with $e^{iqX}$. Equivalently it is the symmetrized covariance of the
signed swap meters on an incoherent pair. The maximum of
$2c^Tr-c^TGc$ is the squared projection. This measures the information
in the linear span. Each setting is sampled on its own copies.
A spectral measurement of the optimal sum of noncommuting meters would
be an additional operation. In particular, no individual nontrivial
tour here beats the idle visibility.

For 1,190 binary banks of $2^{42}$ virtual shots each, simultaneous
Hoeffding bounds with 99% coverage give entry errors below
$2.373\times10^{-6}$, including probability rounding. Subtract
$\epsilon(2\|c\|_1+\|c\|_1^2)$ from the measured quadratic for any
weights, even those selected from the counts. The test checks rounded
rational witnesses. The receipt orders the readers as idle, positive
faces in listed order and negative faces in that order. Gram counts
follow the strict upper triangle by rows. The noise guarantee concerns
sampling under these preparations and this model.

## The ideal comparison and an exact alias

Put $L=C^TC$ for face boundary $C$, $A$ for c2 face areas. If $x$ and
$w_f$ are the edge and face displacement vectors from the
[c5 calculation](../../../sphere.py) divided by $\sqrt{2\kappa}$,
then $X=x\cdot Z$, $Y_f=w_f\cdot Z$ in the joint Gaussian spectral
measure, with $Z$ standard normal. No measured record of $Z$ is required.
Knowing the real $Y$ on a subset would leave squared visibility
$\exp(-q^2\|x-\Pi x\|^2)$, with $\Pi$ projection on their rows. This
follows by averaging the independent residual. It bounds any periodic
reader on those faces. For all faces $X=a^TY$ where $La=C^Te$ and $e$
is the oriented unit seam. The zero-sum flux convention removes the
constant ambiguity.

The distinction between a real phase and a winding matters. The receipt
gives a vector $u$ over the field of seven elements with $Lu=0\bmod 7$
and $(Cu)_e\ne0\bmod 7$ on both exchanges. Shift $Y$ in the central slot
by $2\pi\,45^n Lu/7$, using integer representatives, and leave electric
flux unchanged. This has zero sum. All integer Wilson factors through
$n$ slots either way agree, since the second-order recurrence below has
denominators dividing 45. Yet $qX$ shifts by
$2\pi q\,45^n(Cu)_e/7$, a nonzero fraction of a turn. This excludes an
exact real lift for unrestricted inputs from those finitely many periodic
records. It does not exclude discrimination by a different observable.

## A causal way to improve the lift

Write $R=LA^{-1}/9$ and $H=R(I-R)$. The c2 recurrence is
$Y_{j+1}+Y_{j-1}=(2I-R)Y_j$. Consequently five signed tour weights
$(-1,3,-4,3,-1)$ yield $HY_j$ around their midpoint. In a coherent
comparison the Weyl product adds a scalar phase. Two opposite quadratures
give its modulus. Reading separate phases at successive times and
treating them as commuting data would be invalid.

The eigenvalues of $R$ are strictly between zero and one on zero-sum
fluxes. The lower end follows by connectivity. For the upper end
$9A-L$ has quadratic form half the sum over owners of the squared sum of
their three face values. Equality forces opposite faces across every edge
to agree. [The check](lift.py) finds a single such class. Hence $H$
is invertible there and contracts by $1/4$ in the $A^{-1}$ norm.
On any bounded flux set sufficiently many filters therefore give unique
principal angles, provided the exact filtered spectra are accessible.
For c5 the covariance of $A^{-1/2}Y$ is bounded by
$V I$, $V=\sqrt{12}/36$, from the mode factor
$\sqrt{\lambda/(1-\lambda/36)}/(2\kappa)$ with $\lambda<9$.
The chance of a wrap in any of $N=2562$ filtered phases is at most
$2N\exp[-\pi^2 16^m/(2q^2 V)]$. At $q=4$ this is below $10^{-18}$
for one filter and $10^{-352}$ for two. This is a spectral tail bound.
It supplies no bound on inversion of noisy angles.

There is also a finite coherent comparison requiring **no phase lift**.
End with the original swap meter at slot 0. The two filtered vectors
$H^mY_{-2m}$ and $H^mY_{-2m-1}$ span the full final flux by invertibility
and the recurrence. Express $-X_0$ in those coordinates and round each
of the two real coefficient vectors to the nearest integers. The
$m$-fold convolution of the stencil above implements the resulting
signed turns over slots $-4m-1$ through 0. The arms keep their stock
words between appointments. Equal longitudinal energies cancel. The
remaining displacement has a scalar Weyl phase and two rounding errors.
Each has standard deviation at most
$q\sqrt{NV}/(2\cdot4^m)$ by stationarity and $A\le I$. The triangle
inequality on the vacuum vectors applies also to noncommuting slots.
Thus the squared fringe visibility, read with two preparation phases,
is at least $\exp(-q^2NV/16^m)$. For $q=4,m=7$ this exceeds 0.999985.
This implication uses whole-sphere access, arbitrary finite bookings per
slot and coherent control. Inverting weak modes can require very large
turn counts. Only the stencil and the bound were checked for this
protocol. The counted experiment above uses the smaller local aperture.

**Scope.** These records constrain what observers can reconstruct about
a source. Restoring a fringe by a new readout does not change the bare
exchange energy, establish a proper area or predict a gravitational
response. The [local source test](../DESIGN.md) and the exterior
geometry require their own implications.

From RER run

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.resonant.modular.aperture
python -B -m "$m.measure" --verify
python -B -m pytest -p no:cacheprovider -q model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/resonant/modular/aperture
~~~
