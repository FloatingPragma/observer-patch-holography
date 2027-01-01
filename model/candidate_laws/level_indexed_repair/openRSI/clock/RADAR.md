# The clock that sends and receives its own light

**[PC-003957](https://openrsi.foundation/openrsi-physics/commons/p/PC-003957/) · proposed solution for a stationary quantum source in the test instrument limit.** One observer D tags a local reference photon and the return of its partner. D reports the difference of the two click dates. A superposition of two material shell radii gives two different radar delays. With the source unread the clock shows a mixture. With a coherent source measurement there is a second test, the interference between the two delayed amplitudes. We calculate both, including the shared phase convention, below.

This is an effective general relativity calculation. The [repair experiment](README.md) tests the identity of a pair of events. Deriving the optical Hamiltonian, gravitational coupling and detector from those books would require further premises.

## What is being quantized?

Use units with $c=\hbar=1$. Take the spherical, static sector in four dimensions with a regular centre, flat asymptotics and no incoming independent gravitational waves. The matter system has two orthogonal stable configurations $s=0,1$ of the same mass $M$ measured at infinity. In each, shell material is localized at a different *areal* radius $R_s$. Include the supports in the source. Idealize their stress and density as diagonal in this basis. The radius is a relational area measurement. The radii are held fixed during the experiment and the total energies are tuned equal including binding. These are apparatus assumptions. Allow any density matrix $\rho$ on the two dressed alternatives, including a pure coherent superposition.

Here is a reduction of the constraints before quantization. In static areal coordinates write the radial metric as $-N^2dt^2+A^2dr^2$. With zero extrinsic curvature and no radial current the momentum constraint vanishes. The Hamiltonian constraint and the radial equation preserving staticity give

$$
 A^{-2}=1-2G\mathcal M(r)/r,\qquad
 \mathcal M'=4\pi r^2\rho_{\rm mass},\qquad
 (\log N)'=\frac{G(\mathcal M+4\pi r^3p_r)}{r^2(1-2G\mathcal M/r)} .
$$

Take $\mathcal M=M\,\Theta(r-R_s)$ and zero radial pressure. Tangential supporting stress at the shell ensures conservation and is included in this ideal junction. Equivalently join a flat interior to a Schwarzschild exterior with continuous induced metric. Put $m=GM$, $f(r)=1-2m/r$, $N(\infty)=1$. Outside, $N=\sqrt f$ and $A=1/N$. Inside, $N=\sqrt{f(R_s)}$ and $A=1$. This exact static completion lets us track the error of linearization. We use $2m\ll R_s$. At first order the lapse perturbation is $-m/\max(r,R_s)$ and the radial stretch is $m\,\Theta(r-R_s)/r$.

In the reduced theory each sourced coefficient acts as $\sum_s P_s\,C_s$ with $P_s=|s\rangle\langle s|$. The constraints hold on each component and so on every superposition by linearity. There is no independent copy of a longitudinal gravitational field to trace out. Take the test limit $G\to0$ with $GM$ fixed, **first at fixed bandwidth and finite experiment duration**. The guide, clock and mirror have bounded regularized stresses in this limit. Their own metric perturbations vanish with $G$, as does recoil of the heavy source for bounded momentum transfer. The finite coupling of the metric of the shell to the quantum probe remains. Assume rigid paths, negligible radiation and no unobserved recoil or other path record. Any detector that stores path information requires the overlap correction below. This defines a reduced model with no assertion about arbitrary evolving sources.

## A quantum channel with a common phase reference

D is a stationary tap at areal radius $D>\max R_s$. A radial, lossless, transparent guide has a fixed mirror at $0<a<\min R_s$. Use a massless conformal channel on its world sheet. The guide selects one mode in the four-dimensional apparatus. It avoids assumptions about scattering of a free spherical wave. With $\Pi=A\partial_t\phi/N$ the scalar action gives the generator for $t$ translations

$$
 H_s=\frac12\int dr\,\frac{N}{A}\big[\Pi^2+(\partial_r\phi)^2\big].
$$

Divide by $N_D=\sqrt{f(D)}$ for translations of D's proper clock. Use the vacuum-subtracted free generator on finite excitations. In the optical distance $dz=A\,dr/N$ the equation is the ordinary wave equation. Continuity of $\phi$ and the flux $(N/A)\partial_r\phi=\partial_z\phi$ gives unit transmission at a transparent junction. Unfold the reflection into outgoing and incoming arms with common free leads at D. Impose Dirichlet reflection and use finite-norm positive-frequency packets with the constant zero mode excluded. Absorb the fixed mirror phase into the return port. This fixes the relative phase by a single incoming and outgoing mode convention at the same station on both branches.

A mode of positive frequency $\omega$ on D's clock gains the phase $\exp(i\omega T_s)$, where the round trip is

$$
 T_s=2N_D\left[\frac{R_s-a}{\sqrt{f(R_s)}}+D-R_s+
 2m\log\frac{D-2m}{R_s-2m}\right].
$$

The joint scattering operator $\sum_s P_s\otimes\exp(i\hat\omega T_s)$ is unitary. In particular it acts on the off-diagonal source amplitudes. For fixed radius ratios the first-order result is

$$
 T_s=2(D-a)+2m\left[2\log(D/R_s)+1-a/R_s-(D-a)/D\right]+O(m^2/D).
$$

The derivative of the displayed approximation with respect to $R_s$ is $2m(-2/R_s+a/R_s^2)<0$. As a control, move the mirror out to $b>\max R_s$ below D. Both times become $2N_D[D-b+2m\log((D-2m)/(b-2m))]$. The field at the station has stayed the same throughout. Which part of the trip crossed the shell matters.

## The distribution D measures

Launch two distinguishable modes together. In total frequency $\Omega$ and signal frequency $\omega$ take the normalized amplitude $h(\Omega)g(\omega)$ with supports $[3B,4B]$ and $[B,2B]$. The local reference has frequency $\Omega-\omega>0$. The change of variables has unit Jacobian. The two detectors use the canonical covariant positive-frequency time POVM, obtained by extending amplitudes by zero, Fourier transforming with kernel $e^{-i\omega t}/\sqrt{2\pi}$ and measuring arrival time. This ideal clock is a quantum apparatus with a specified response. No self-adjoint time operator is required.

The start is the reference click at D, dated $u$. The stop is the click from the reflected arm, dated $v$ on the same clock. Keep all signed delays $d=v-u$, including the small negative tail of a pulse. Fourier transformation gives

$$
 \Phi_s(u,v)=\widetilde h(u)\widetilde g(v-u-T_s),\qquad
 K_d=\sum_s P_s\widetilde g(d-T_s).
$$

The unknown common launch origin drops out on integration over $u$. For any subsequent analyser with effects $F_j$ on the dressed source, including a coherent recombination if available, the joint density is

$$
 p(d,j)=\operatorname{tr}(F_j K_d\rho K_d^\dagger),\qquad
 p(d)=\sum_s\rho_{ss}|\widetilde g(d-T_s)|^2 .
$$

Parseval gives $\int K_d^\dagger K_d\,dd=I$. For an equal in-phase superposition prepared and analysed in the same convention, the probability of a plus result after discarding the clock reading is $(1+\operatorname{Re}\Gamma)/2$, with

$$
 \Gamma=\int |g(\omega)|^2 e^{i\omega(T_0-T_1)}d\omega.
$$

This is an asymptotic measurement. A finite apparatus chooses a common final section after a bounded click window. Keep a separate outcome for clicks outside the window. The integrated effects on the retained region are those above before integration over $u$, weighted by $|\widetilde h(u)|^2$. The omitted mass tends to zero by normalization as the window expands after the test limit. The coherent test requires a shared phase reference, access to the dressed source and no distinguishable unaccounted trigger, support or storage records at that common section.

An ignored tag in state $e_s$ multiplies each $s,s'$ cross term by $\langle e_{s'}|e_s\rangle$ for factorized branch tags. Orthogonal tags erase this signal while leaving the clock marginal unchanged. The pure propagation answer assumes no such tag. Delay-dependent or entangled records require using the full joint instrument.

## Changing the spacelike slicing

The data for the experiment are the source alternatives, the material paths and the port amplitudes at identified events. Pull back the metric, paths, reflection, detector switchings and solution together under any regular change of coordinates. The induced line element along D and the null paths between the marked intersections are invariant. The scalar junction conditions express matching of field and normal flux. Consequently the map of incoming waveform to outgoing waveform, both as functions of D's proper readings, is unchanged.

For example let $t'=t+\chi_s(t,r)$ with spacelike sections and positive time orientation. Each leg's coordinate duration changes by the difference of $\chi_s$ at its endpoints. At the reflection those corrections cancel between legs. At D use $d\tau=N_D\,dt'/(1+\partial_t\chi_s)$ at fixed areal D. This removes the two remaining endpoint terms. On a finite window one may use $\chi_s=\beta_s t+b_s(r)$ with sufficiently small slopes and smoothly taper the change to zero in space and time. Fix the asymptotic frame. Independent changes of the physical time reference at infinity need not be gauge. Even different scalings on the two components cancel separately. Holding the old coordinate start fixed generally fails. With spatial relabelling as well one must use the full tangent to D.

To see why this argument works on coherent superpositions, use the solution space of the unfolded channel. On each sector let $E_{s,X}$ restrict a solution to its field and normal momentum on an admissible spacelike Cauchy section $X_s$. Require a complete section of the apparatus including the leads, with the same physical boundary conditions. This map is invertible by the wave equation and symplectic by conservation of its symplectic current. The two sides of a junction cancel, and the reflecting end carries no flux. The common incoming positive-frequency convention defines a complex structure $J_s$ on solutions. Give the data space the transported structure $E_{s,X}J_sE_{s,X}^{-1}$. Restriction is then complex linear and isometric for the induced one-particle norms.

With this convention take $W_X=\bigoplus_s\mathcal F(E_{s,X})$, the direct sum of the corresponding bosonic Fock isometries onto the section fibres, acting trivially on unchanged lab records. Fix the vacuum phase by the common incoming convention. The transport $W_Y W_X^\dagger$ composes exactly through every intermediate section. For any event effect $Q$ transform both state and effect by the same $W_X$. An off-diagonal block transforms on the left by the restriction in one sector and on the right by the adjoint in the other. All restriction factors cancel in the trace. Thus also the input matrix elements giving $K_d^\dagger F_j K_d$ agree. This covers embeddings controlled by the two radius projectors. Changing the analyser's relative phase independently would change the experiment.

This uses reduced observables and a transported representation on each section. It requires no implementer for arbitrary embeddings on a single fixed instantaneous Fock representation. That distinction matters for the [Torre–Varadarajan obstruction](https://arxiv.org/abs/hep-th/9811222). The construction makes no claim of a quantization of unrestricted parametrized fields or a representation of every gravitational constraint outside this sector.

## Resolution and the classical reading

Choose $g=\sqrt{2/B}\sin(\pi(\omega-B)/B)$ on its support and zero elsewhere. It is real and vanishes at both ends. By Parseval and the norm of its derivative, the conditional mean of $d$ is $T_s$ and its variance is $\pi^2/B^2$. The chance of an error beyond $\eta$ is at most $\pi^2/(B\eta)^2$. For a localized classical source this converges to the proper time of D between emission and return. If the radius remains unresolved the corresponding classical mixture persists. In the exterior control $\Gamma=1$.

One must check the phase error when resolving a weak field. The norm difference of two delay operators on the signal band is at most $2B|\Delta T|$. For example, after the test limit take $\epsilon=m/D\to0$ with $BD=\epsilon^{-3/2}$. Then $Bm\to\infty$ while $Bm^2/D\to0$. Two distinct fixed radius ratios separate by many pulse widths and the omitted second-order phase still vanishes. The [numerical checks](test_clock.py) compare independent evaluations of the overlap, the weak-field and exact delays and a change of slicing.

## Relation to earlier calculations

The [earlier Commons shell answer](https://github.com/OpenRSI-Foundation/physics-commons/issues/4353) times two emissions whose common propagation delay cancels. Here the clock compares a local arm with a reflected one. An explicit transmission channel determines the coherence of the returned modes. The analyser, support and ideal channel remain supplied. For related questions see [proper time in reduced linearized gravity](https://arxiv.org/abs/2103.08044), [the choice of clock and gauge](https://arxiv.org/abs/2609.22890), [time delay as a relational observable](https://arxiv.org/abs/1111.7127) and [a field detector in superposed shells](https://arxiv.org/abs/2611.07041).
