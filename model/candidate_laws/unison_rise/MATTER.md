# A transported standard for Rise

**2a → 2b · Proposed experiment and conditional implication.** Can two
homes read the same changing mass from a passing signal, predict the
rest hand's phase, and read a scalar in the same units? The
[classical pulse test](PROBE.md) implements the transport comparison
below. The moving ray and scalar tag remain proposals.
The [Arc timing control](../unison/round_screen/CRESTS.md) and
[gain ambiguity](../unison/round_screen/BULK.md) motivate it.

## Two receivers, three writes

Use a weak test field \(u\) on the same corners, with the same calibrated
optical step \(\delta\) per active write and the same massless optical
operator \(K\) as the [pinned Arc wave](../unison/round_screen/CONVERGENCE.md).
The pin stays in \(K\). On the unit cylinder its limit is
\(-\Delta_{S^2}+1/4\). Give the test field a local interaction energy
\(\lambda^2\chi^4u^2/2\) with the Rise reference. This supplies an optical
mass \(M=\lambda\chi^2\), \(\lambda>0\). The rest transition has optical
rate \(\omega=\mu\chi^2\). The shared power of \(\chi\) is a **design
choice**. The packet must have its own launch, propagation and reports.
The instrument never consults the hand to update the packet. Take the
test limit with negligible disturbance of the reference.

Home 0 launches opposite small momentum impulses at its corner \(A\)
in separate preparations. Home 0 and the home reading adjacent corner
\(b\) compare signed position responses after delivery of the sealed
histories. Use half the difference of the two means at each corner,
in a fixed position gain, with zero pre-launch contrast. Repeat with
\(\lambda=0\). Each run must include the actual settlement and readout.
Retain stops, missed windows and failed sign checks. Use the same
preparation and matched active labels. Neither a shared simulation
noise seed nor a comparison between runs gives an online detection.
The implemented noiseless detector starts from zero, so one signed
launch suffices by odd symmetry. Both its mass settings run together.

**Finite identity.** For an externally fixed reference path over the
short test, use the staggered kick and drift with diagonal mass kicks
centered at each boundary \(j\). After launch the mean contrast obeys

    r₀ = 0,    r₁ = F e_A,
    rⱼ₊₁ = (B − δ² diag(Mⱼ²)) rⱼ − rⱼ₋₁,    B = 2I − δ²K.

This requires additive centered readout and recoil with no differential
drive or selection by the probe noise. Superscript 0 denotes the
mass-off control. For \(B_{bA}\ne0\) the two readings are

    (r⁰₂/r⁰₁ − r₂/r₁) at A = δ² M_A,1²,
    (r⁰₃/r⁰₂ − r₃/r₂) at b = δ² (M_A,1² + M_b,2²).

Indeed \(r_2(b)=F B_{bA}\). The only changed terms of
\(r_3(b)/F\) are the two ways to stay once at an endpoint and cross
once. The second reading minus the first recovers the later mass at
the neighbour. No threshold or assumed lapse enters. For a path of
random references these formulas apply conditionally under the same
noise hypotheses. Unconditional averages can return mean **squares**.
Keep joint confidence intervals for the four ratios, reject unresolved
denominators and propagate the subtraction before taking a square root.
A drift in position gain between writes requires separate calibration.
An isolated oscillator at every home fails the transfer check.

## What three epochs decide

Repeat the test at three optical epochs \(p<t<q\) with \(q-p<\pi\).
Freeze the mass unit at one of them. Compare against the constant-mass
control and predict the rest hand's intervening phase as
\((\mu/\lambda)\int M\,d\eta\) with one calibration of the ratio.
An integral requires resolved samples between the endpoints or a
specified interpolation law. Check other stations and reversed launches.

**Conditional theorem.** On a positive homogeneous continuum solution
of \(\chi''+\chi/4=3\chi^5/4\), set \(f=\chi^{-2}=\lambda/M\).
Differentiating gives

    C = 4χ′² + χ² − χ⁶ constant,    f″ + f = (3C/2) f².

The observed reciprocal masses can be used up to a common multiplier.
The middle discrepancy

    [sin(q−t) f(p) + sin(t−p) f(q)] / sin(q−p) − f(t)

has exactly the sign of \(C\). In fact it equals \(3C/2\) times the
integral from \(p\) to \(q\) of \(G(t,s) f(s)^2\,ds\), where

    G(t,s) = sin(min(t,s)−p) sin(q−max(t,s)) / sin(q−p).

This is the positive Dirichlet inverse kernel of \(-\partial_t^2-1\).
Thus exact agreement at the third epoch forces \(C=0\) within this
family. Then \(f'^2+f^2=1\) by the first integral, so \(f\) is a shifted
unit cosine on the positive interval. For example \(\chi=1,\chi'=0\)
at the origin already selects this branch at preparation. A positive
constant solution \(\chi^4=1/3\) fails the check. A finite integrator,
clock error and statistical intervals must enter the discrepancy before
drawing a conclusion. Agreement to finite accuracy allows nearby \(C\).

## Which unit would this select?

Assume a common optical chart and a conformally coupled probe of
**constant proper mass** \(m\) in \(a^2(-d\eta^2+d\Omega_2^2)\). The
rescaling \(u=a^{1/2}u_{\rm proper}\) in the massive conformal wave
equation gives the optical mass \(M=ma\). Hence the readings fix
\(a/a_* = M/M_*\) and \(d\tau=a\,d\eta\) at rest up to one unit.
For \(C=0\) this gives \(a=L\sec(\eta-\eta_0)\), \(L=\lambda/m\).
This is the de Sitter screen geometry. Replacing the two-sphere by a
three-sphere additionally needs the [bulk transfer](../unison/round_screen/LATITUDE.md)
and the same standard away from the equator.

**Independent motion check.** Launch a narrow packet along a great
circle. Use nearby receiver pairs and optical ranging to estimate two
nonzero speeds \(v_i\) well below the light speed. A freely falling
timelike trajectory conserves \(a\gamma v\), by the cyclic angular
coordinate in the proper-length action. Thus the predicted ratio is

    M₂/M₁ = γ₁ v₁ / (γ₂ v₂),    γ = (1−v²)⁻¹ᐟ².

Conversely the speeds alone fix the scale ratio within the homogeneous
geodesic class. Use other release momenta and directions as held checks.
This formula for a wave packet needs a timelike ray limit. In that
limit the dispersion is \(H^2=k^2+M^2\), with \(k\) conserved and
\(v=k/H\). Bound bandwidth, curvature, lattice dispersion, variation
over a cycle and detector delays before treating a crest as this ray.
The first front is null. The three-write identity does not require a
ray approximation.

## Scalar gain from the same test

At one endpoint switch on a weak signed coupling
\(M\mapsto M\pm g O\), where \(O\) is a dimension-one optical scalar
tag in the same channel as the proposed scalar reading. The equatorial
candidate uses the [calibrated square](../unison/round_screen/LATITUDE.md),
whose elementary field has weight one half. For a resolved classical
tag the difference of the inferred mass squares gives

    (M₊² − M₋²)/(4g M²) = O/M = Φ_proper/m.

Here the proper mass shift is \(\pm g\Phi_{\rm proper}\), with a
transported dimensionless coupling \(g\). A scalar meter reading
\(Y=d\,O\) must therefore convert by a factor proportional to
\(1/(d M)\). Compare the shift with the meter at another epoch and
centre without readjusting \(g\). Reversal and a zero tag check offsets.
For a fluctuating tag the immediate signed response reads a first
moment under a fixed reference. Transferring the gain to ordered quiet
pairs requires linear response of that same operator with the same
normalization and independent checks of recoil, ordering and noise.
A classical tag alone cannot establish those hypotheses.

**Remaining ambiguity.** For any positive \(\Omega(\eta)\), replace
\(a\) by \(\Omega a\) and divide the proper mass, proper transition rate
and proper scalar by \(\Omega\). All optical coefficients, phases and
mass shifts survive. The same curves can then be attributed to a force
from a changing mass. A stable proper mass or a separately justified
force-free trajectory rules out that freedom on its tested domain.
The reference interaction by itself supplies neither. The
[OPH common scalar proposition](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1995)
also asks for matched changes of centre, dilation comparisons of ordered
pairs and one clock and length normalization. Those comparisons and
physical depth remain open for this proposal.
