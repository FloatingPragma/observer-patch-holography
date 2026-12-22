# Which clock effect would a curved ball require?

21 December 2026 · [Accord rule and actual L0 journal](README.md)

**Result.** A charge-preserving exchange clock gives a specific inverse
frequency difference without a programmed gravitational potential.
It matches the scalar curvature response of a round three-ball at
first order **if** the exchange labels really are spatial harmonics,
the same source supplies the regional first law, and independent
propagation fixes the reciprocal spatial scale. These conditions are
open. An alternative clock made of identical interactions gives an
opposite sign. The common lapse identification fails for the two
directly coupled clocks.

The clock calculations below test finite operators. The [L0 experiment](audit.json)
uses one passive pair per question and records signs. It does not run
the two-clock or four-hand controls, measure a spatial field, or set
a pulse duration by a reconstructed proper clock.

## Work backwards from the observer's prediction

Consider a static reading $-N^2dt^2+h$ with round reference $h_0$ of
radius R and $h=e^{2f}h_0$ to first order. Suppose stationary clocks
and three independent directions of signal propagation establish
$f=-\delta\log N$. This requires a ruler or a transverse propagation
test. A change of a single detector's rate cannot establish it.

For a reference geodesic ball of radius L put $k_0=1/R$ and
$W=(\cos(k_0r)-\cos(k_0L))/(k_0\sin(k_0L))$. W vanishes at the
rim, with outward derivative −1. The identity
$(\Delta+3k_0^2)W=-3k_0\cot(k_0L)$ and integration by parts give

$$
 \delta A|_V = 2\int_{\partial B} f\,dA -
 6k_0\cot(k_0 L)\int_B f\,dV
 = 2\int_B W(\Delta+3k_0^2)f\,dV .
$$

The second term in the middle expression moves the rim to undo the
volume change. Its coefficient uses the mean curvature of the round
rim. This calculation uses the geometry only. Assuming the
[regional OPH hypotheses](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2605)
$\delta S=2\pi\int_B W\delta\rho\,dV$ and
$\delta S+\delta A|_V/(4G)=0$ on all sufficiently small balls gives
$-(\Delta+3/R^2)f=4\pi G\delta\rho$ for continuous variations.
The [saturation theorem](../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L35)
can supply the stationarity step if its ceiling and fixed-volume
premises hold. The first law here is a separate hypothesis, in the
spirit of [Jacobson's entanglement equilibrium argument](https://arxiv.org/abs/1505.04753).

The [three-sphere scalar eigenvalue](https://ccom.ucsd.edu/~lindblom/Publications/99_GRG.49.140.pdf#page=2)
is $\ell(\ell+2)/R^2$ for $-\Delta$. Under the relative-frame
interpretation $\ell=2j$, set $n=2j+1$. Thus

$$
 (n^2-4) f_j = 4\pi G R^2\,\delta\rho_j.
$$

For j=1 and 2 the required divisors are 5 and 21. The null mode at
j=1/2 would require a vanishing source projection on a closed round
chart. The controlled four-target preparation has no half-integral
j. It tests neither this compatibility nor a homogeneous background.

**[Which source was measured?](WORK.md)** If the input is added
work per reference cell, changing the proper volume can cancel
the curvature term. Under the stated background condition the
same gravity test then requires divisors 8 and 24. Matching the
first two divisors to clock frequencies alone cannot decide this.

## The finite comparison that gives these divisors

[Direct calculation](passive.py) · [Full results](passive.json)
· [Lean algebra](Accord.lean)

Use $M=4$ spin-half targets and their total spin J. Since a swap is
$(I+\sigma_C\cdot\sigma_i)/2$, the stored disagreement is
$H=M/2-\sigma_C\cdot J$. The Pauli product gives
$(\sigma_C\cdot J+1/2)^2=J^2+1/4$. At fixed j the high and low
costs differ by n. In a given branch let $t$ be the probability
that flipping C by π about the test direction exchanges branches.
For charge cost $E$ the mean flip work is $-4(E-M/2)/3$ under
isotropy or the twelve-port average. It is $-nt$ at high cost
and $nt$ at low cost, giving $t_\pm=2(n\pm1)/(3n)$.

Let the free probe cost be $k(I-X)$ and apply the protected
bridge $g(I-\sigma_C(u)Z)/2$. The free clock gap is $2k$.
In the X basis the nonconstant bridge flips the clock, leaving
the source branch alone with weight $1-t$ or changing it with
weight t. At the common return $T=2\pi$, integer k and odd
$n>1$ give no first-order resonance. For initial clock phase
measured by $\langle Z\rangle+i\langle Y\rangle$ the coefficient
of $g^2$ in the fractional phase advance is

$$
 q_k(t)=\frac{1}{8k}\left[\frac{1-t}{k}+
 t\left(\frac{1}{n+2k}-\frac{1}{n-2k}\right)\right].
$$

Indeed each intermediate state contributes squared matrix element
$g^2/4$ times the inverse signed gap. Subtract the two clock
energies and divide by $2k$. Equivalent direct time evolution
uses the full joint Hamiltonian, differentiating its exponential
through second order. At the return the leading correction is
a rotation. The four checked clock preparations include a complex
relative phase and a coherence reversal.

For a mixture at fixed j the coefficient per unit change of E is

$$
 \frac{q_k(t_+)-q_k(t_-)}{n}
   =-\frac{1}{6k^2(n^2-4k^2)} .
$$

At k=1 this is the desired shape. The sign uses **positive
disagreement** as energy. Reversing the source calibration would
reverse the sign. The energy here is the exchange cost. Passive
readout energy, repayment and equivalent gravitational weight
remain unestablished.

The actual mark is the positive Y answer starting from Z=+1.
Thus the leading derivative of mark probability per unit E is
$-\pi g^2/[3(n^2-4)]$ and its baseline is 1/2. Identifying the
mark rate with lapse gives a different common coefficient than
using the coherent phase directly. One must choose and independently
calibrate a clock. At the actual strength g=1/2 the two exact
mark slopes are −.04624 and −.01158. The ratio is 3.994, compared
with 4.2 at vanishing g. The weak equation is not exact at this
setting.

The Lean calculation checks the rational shift, contrast, spatial
factor, rate sign and weighted finite sum. For phase normalization,
$6D_i f_i=g^2 e_i$, $D_i=n_i^2-4$, with independent density
conversion $\delta\rho_i=c e_i$ satisfying
$g^2=24\pi GR^2c$, implies the regional balance after summing
against any given ball weights. It does not prove the spin
reduction, spatial interpretation, value of G or existence of
the required physical calibration.

## A second clock falsifies a universal reading

[Unit interactions](unit.py) · [Comparison](unit.json)

Keep the same star and the same charge-preserving bridge. Replace the
pair by one excitation on a central hand and three leaves. All three
internal links have unit disagreement strength. On a clock of d hands
the one-up restriction is the star graph Laplacian. The uniform and
radially opposed vectors have gap d. The central sign couples these
two vectors with squared contrast $4(d-1)/d^2$. The remaining modes
are dark to this preparation. The diagonal component can reduce
contrast. At the common return the energy-dependent phase slope
gets the squared contrast factor. The direct calculation checks
two initial phases.

| Clock | j=1 | j=2 |
|---|---:|---:|
| Protected pair | −1/30 | −1/126 |
| Protected four hands | +1/224 | −1/288 |
| Pair without charge protection | −1/27 | −1/75 |

All entries are leading fractional phase shifts per unit cost and
squared bridge strength. Retaining the two clocks as direct local
probes cannot give one lapse at j=1 under positive common calibration.
A universal time reading could instead arise from admitting all
internal motion on one shared local mark. The runner implements the
mark and gates load repair. Universally calibrated free clocks and
propagation still need to be shown.

[Earlier nine-hand control](encounter.py) · [Results](encounter.json).
The earlier convention used +SWAP. An emitter pair, receiver pair
and unprotected star evolved together. The response mixed in the two
bridge strengths gave $-1/[3(n^2-4)]$ per unit of that energy at the
first return, while the receiver alone gave $+1/(3n^2)$. Reversing
receiver coherence at fixed free readings reversed the mixed term.
An initial check incorrectly assumed the imbalance also returned.
Its transient $4sW/(n^2-4)^2$ cancels only at the second return,
where s is the receiver swap expectation and W the signed flip cost.
Those observations motivated the separate passive test.

## What a record can actually carry

[Instrument and disturbance](memory.py) · [Short pulses](memory.json)
· [Coherent extension](emission.py) · [Bounds and alternate durations](emission.json)

For each sign y, average the actual instrument over the twelve
directions. Its adjoint maps each of the two branch projectors to a
linear combination of them at fixed j. The calculation verifies the
whole matrix, including off-diagonal blocks, with residual below
$10^{-11}$. The reason is proper-turn covariance. On the fixed-j
space, endomorphisms have rotation ranks at most $2j+1\le5$.
The uniform icosahedral directions integrate these ranks exactly
(odd moments vanish and the second and fourth moments are isotropic).
Target multiplicity copies are spectators. Hence the averaged effect
is scalar on each coupled spin by rotational symmetry. Conditioning
on each individual direction need not give this reduction.

For the direction-blind reader the two-by-two matrices jointly
describe the answer and next cost. No intermediate cost observation
is necessary. To bound discrimination error one can couple to a
fixed-sector Bernoulli sequence until the first change of sector.
Add the binomial tail to the probability of a change. At the
runner strength this bound is weak. In an exploratory alternative
with $g=1/32$ and 1,024 coherent cycles per question, the bound
is .021 for j=1 after 52 questions and .0033 for j=2 after 443.
These are finite instrument predictions with a long supplied
interaction. No such exposures were used in the actual run.

A possible reciprocal wave could use the positive effect
$E_+=\sum_u K_{+,u}^\dagger K_{+,u}/12$. Prepare the direction
coherently, couple the pair, flag the positive branch and undo
the interaction and preparation. The block with a positive flag
and clean workspace equals $E_+$. Repeat with another clean
workspace on the same memory. The outgoing block equals $E_+^2$,
so a definite cost with tick probability p gives amplitude $p^2$.
A mixture gives an excess $\mathrm{Var}(p)$ over the square of
its mean in the returned projection. Entanglement with the memory
must then be tracked. This is a proposed coherent operation.
Recording each path would change it.

**Decisive next comparison.** Independently reconstruct the bearings,
propagation times and angular multiplicities of a transported response
before using j as a spatial label. In particular the cost of turning
all targets by an ordinary rotation O has orientation dependence
$\langle\sigma_C\cdot OJ\rangle$. This alone contains only vector
matrix elements, even for the j=2 preparation. Labelling that
preparation a spatial harmonic would put the desired dictionary
into the analysis. A spatially resolved comparison on the same
histories must supply that missing information.
