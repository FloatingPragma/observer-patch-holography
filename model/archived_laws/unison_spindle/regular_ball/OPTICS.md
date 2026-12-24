# What can a receiver predict about light without choosing a radial profile?

**A conditional optical bound survives.** On 134 of 137 settled
L2 Spindle histories, homes 0 and 319 can separately bound
the decrease of integrated squared mean curvature at first order
under the stated scalar and gravity assumptions. Each calculation
uses one history. The same bound works for a detector reading
the wall, a normalized radial average or any convex mixture.
No choice of the other field coordinate or budget for driving
the field enters. There is no direct measurement of this
curvature in the journals.

[Plan](OPTICS_PLAN.md) · [Reader](optics.py) ·
[All histories](optics.json) · [Finite algebra](Optics.lean) ·
[Checks](test_receiver.py) · [Replay](REPLAY.md)

## 2a · What each receiver reads

After delivery, match each active closing with the following
opening average by origin label. Keep one Spindle active write
per clock step, modular interval $\pi/(6\log 3)$ on the supplied
reference. Keep the common chart and alignment. Read the two
angular electric powers from the paired means. No hand sign,
loop trace, gain history, predicted direction or simulated
field enters these powers. Compare the two readings' difference
as a blank. Use a second basis from an incidence singular value
decomposition to check both powers.

Use [noncentral chi-square inversion](GRAVITY.md#the-energy-test)
with one tail of $0.01/(137\times2\times4)$ for both ends
of each power and blank interval. The observations use
14,959 pairs. The smallest blank tail is above 0.00067.
The largest scaled discrepancy between bases is below
$5.6\times10^{-15}$. These are simultaneous 99% limits for
the specified independent Gaussian instrument, conditional
on the preparations. The study is a follow-up on reused data.
No pooled detection is counted as an individual one.

| Spindle histories | Positive lower limit | Unresolved |
|---|---:|---|
| [Original ball](README.md) | 28/28 | None |
| [Clock](loop.json) | 12/12 | None |
| [PR validation](validation.json) | 46/48 | L2-426093, L2-460093 |
| [PR receivers](validation.json) | 47/48 | L2-502093 |
| [Selected booking](RECEIVER.md) | 1/1 | None |

The selected history is the one fixed for the work test. The
other 31 bookings in that selection are outside this analysis.
A zero lower limit means that this instrument and test leave
zero possible. It is no evidence for zero gravity.

## 2b · A lower bound common to the detector choices

Assume a regular unit ball about a flat reference, one massless
classical conformal scalar $\phi$, no other gravitational source
and the [linearized Einstein constraint](GRAVITY.md).
The surface derivative concerns cuts at fixed recorded labels.
It is a derivative in a positive coupling $g$ at zero, **not**
a time derivative. Keep the two gains $B_\ell$ and wall factors
$S_\ell=b_\ell(1)^2$ of the [calibrated first modes](WAVE.md).
For any real angular component of degree $\ell=1,2$, let $u$
be its radial coefficient in $\phi$. Define

$$
D=\int_0^1[r^2 u'^2+\ell(\ell+1)u^2]dr,\qquad
N=\int_0^1r^2u^2 dr,\qquad T=u(1)^2.
$$

The measured signal $P/B_\ell$ may be either $u(1)/b_\ell(1)$
or $\int_0^1 r^2 f u\,dr$ with $\int_0^1 r^2 f^2 dr=1$.
Allow a convex combination varying with component and cut.
Any other radial content, including unmeasured harmonics, may
be present. The physical assignment of these gains is supplied.

The harmonic extension gives $D\ge\ell T$. For the calibration
coefficient $\beta=0.3626438720\ldots$, use the first Robin
eigenvalue $q_\ell^2$. Its variational inequality applies
to **every** regular $u$, including those without this
boundary condition. Apply the harmonic inequality also to
the normalized eigenfunction itself. Then

$$
D+\beta T\ge q_\ell^2 N\ge(\ell+\beta)S_\ell N,\qquad
D\ge\ell S_\ell N .
$$

For the last step use $T\le D/\ell$. Cauchy bounds every
squared radial average by $N$. Both wall and radial readings
therefore obey $D\ge\ell S_\ell(P/B_\ell)^2$, as does any
mixture by convexity. For $0\le a\le\beta$, interpolation of
$D$ and $D+\beta T$ gives the stronger
$D+aT\ge(\ell+a)S_\ell(P/B_\ell)^2$.
This argument leaves the unmeasured velocity free.

[Independent checks](optics.py) use the inverse radial operator
on the first eigenfunction. With $a=2\beta/3$, the regular
solution of $-\Delta_\ell h=b_\ell$, $h'(1)+ah(1)=0$ is
$h=[b_\ell+(\beta-a)b_\ell(1)r^\ell/(\ell+a)]/q_\ell^2$.
The reciprocal of $\int r^2 b_\ell h$ gives a stronger coefficient
for this particular projection. It is 5.199 and 12.184 for the
two degrees, compared with the common 4.125 and 8.825.
[Polynomial trials](test_receiver.py) check the quadratic forms
also at $a=0$.

## The prediction and exactly where it needs a boundary measurement

Write a bar for a mean over the same paired cuts. Set
$K=\tfrac12\int_B(\phi_u^2+|\nabla\phi|^2)$, with $\phi_u$
here denoting the field's time derivative, and
$F=\int_{\partial B}\phi\,\partial_r\phi$ using the outward
normal. For a conformal scalar the integrated improved energy
is $M=K-F/3$. Let $\mathcal H=\int_{\partial B}H^2dA$.
With the stated geometry and source the [integrated
constraint](GRAVITY.md#test-the-first-closing-of-the-old-solution)
gives $\mathcal H'=-4M$. A station network could compare the
same areas and the two null expansions, with the null normals
mutually normalized. The squared time component of the mean
curvature vector enters only at second order around this reference.

* **With the original Robin condition** on every component at
  each cut, $F=-\beta\int_{\partial B}\phi^2$. Sum the bounds
  at $a=2\beta/3$ over the eight measured components and discard
  nonnegative terms. On [L2-788093](receiver/reading.json),
  the mean measured squared-signal lower limits are 9.9376 and
  5.7948. Thus $\overline M\ge1.5299$ and
  $-\overline{\mathcal H'}\ge6.1197$ in the supplied units.
  The mean Hawking mass derivative is at least 0.06087.
* **Without prescribing the normal derivative**, the same
  calculation at $a=0$ gives a lower limit $L$ for $\overline K$.
  This follow-up to the Robin comparison uses the same power
  intervals. On L2-788093, $L>1.27528$, so
  $-\overline{\mathcal H'}+4\overline F/3>5.1011$.
  Establishing **$\overline F<3.8258$** suffices for the
  sign of the optical response on these cuts. A normal derivative
  on a single angular mode would leave the other contributions
  open. The comparison needs a bound for the whole surface term.

These inequalities do not set the coupling in human units.
For example, the first predicts a decrease at least
$6.1197g$ in the linear term. Higher orders and apparatus
precision govern a comparison at finite $g$. Neither the
growth of a material volume nor an expansion history follows.

### A control that reverses the optical sign

The missing surface term matters. Permit a smooth extra monopole
with no Robin constraint. Near a sampled time $u_a$ use
$\psi=z[r^2+3(u-u_a)^2]$. It solves the wave equation.
It is the spherical average of $3z(u-u_a-n\cdot x)^2$.
Use the [smooth plane-wave construction](WAVE.md) to put this
profile near every cut. Its angular projections onto both
measured bands vanish, including at the wall. For a baseline
using just those bands the integrated cross terms vanish.
Per unit solid angle at a sample the added $K$ is $2z^2/5$,
$F$ is $2z^2$ and $M$ is $-4z^2/15$. A sufficiently large
finite $z$ reverses the first-order sign. This control changes
the boundary drive and could be seen with a monopole detector.
It is a mathematical alternative for the tested reports, never
a replacement for a Spindle simulation.

### What the OPH proof still requires

The finite implication uses an identified scalar stress and
Einstein balance. The [spacetime paper's hypotheses](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L3631)
include independent clock and area comparisons, stationarity
at fixed volume and compatible stress in ten frames.
[Stationarity on a fixed-volume path](../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean)
and [the limitation of agreement alone](../../../../Lean/ObserverPatchHolography/EinsteinBranch/Consensus.lean)
do not identify this scalar or supply those readings. The
[finite algebra](Optics.lean) proves the transfer of the bounds
and the sign once the geometric identities and calibrated inputs
hold. The full physical premise remains open.
