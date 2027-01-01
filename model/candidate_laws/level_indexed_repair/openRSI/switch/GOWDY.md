# Two turning clocks from the longitudinal response to gravitational waves

**[PC-001069](https://openrsi.foundation/openrsi-physics/commons/p/PC-001069/) · 2a and 2b.** Two teams compare the geometry of the same closed universe. One keeps the first two Fourier harmonics of a metric reading. The other keeps just the first harmonic and uses a different reference expansion. Both of their clock readings reverse. What probability should each report for a specified power in the third harmonic?

In polarized vacuum Gowdy gravity on the three-torus there is an exact answer on the sectors below. It uses the nonlinear Einstein equations, a globally constrained field with infinitely many active degrees of freedom, and clocks formed from the gravitational variables. For the supplied preparation the third-harmonic probability is **0.466171** at the shared event. Suppressing a clock's branch can replace it by **0.087721**. In a second preparation the matching branch changes.

This is a controlled subproblem. The spacetime has two Killing directions, and the orbits' area supplies an intrinsic global parameter for constructing the local descriptions. The quantum clocks read specified action-dependent contributions to a metric coefficient. We give a control distinguishing them from measurements of the unfiltered quantum metric. We do not quantize the unreduced local constraints, assume the two readings are the only possible clocks, or identify either with a microscopic OPH payment count.

## Why a different background is needed

A free tidal field on a flat torus solves linearized equations. [Brill and Deser](https://doi.org/10.1007/BF01645610) show why that is insufficient to guarantee a nearby family of exact solutions on a compact slice. Instead of extrapolating those waves, choose a sector where metric reconstruction and a global integrability condition can both be checked exactly. This changes the gravity model from free perturbations on flat space to an exact expanding family. It does not lift arbitrary flat-torus perturbations.

Our starting results are [Ringström's Gowdy equations](https://link.springer.com/article/10.12942/lrr-2010-2) and the [Corichi, Cortez and Mena Marugán reduction and quantization](https://arxiv.org/pdf/gr-qc/0603006) (CCM, especially Eqs. 2.1–2.10 and the rescaled field construction). [Chen's accepted PCR-11636, §4.1](https://github.com/TianyuCodings/physics-commons-solutions/blob/6143590f3f7816efda165ad572c45d7f146867cf/PC-001069/submission/SOLUTION.md) uses covariant phase measurements for a homogeneous geometry with inhomogeneous matter. Here the inhomogeneous degrees of freedom are the vacuum metric itself. The additional steps are to extract two different geometric contributions, prove that their turns separate, and transport a third-harmonic detector including the residual translation constraint. For the general use of a shared description to change clocks see [Höhn and Vanrietvelde](https://arxiv.org/abs/1810.04153). We make no priority claim.

## The readings and the nonlinear constraint

Write $\theta,\sigma,\delta$ for marked angular variables of period $2\pi$. In areal coordinates take

$$
 ds^2=t^{-1/2} e^{\lambda/2}(-dt^2+d\theta^2)
       +pt(e^{P}d\delta^2+e^{-P}d\sigma^2),\qquad p>0,\quad t>0 .
$$

The two Killing directions are marked. The orbit area in units of $(2\pi)^2$ is $pt$. Half the log of their squared length ratio gives $P$. The parameter $p$ is the conserved global normalization in CCM, with $\log p$ the momentum of the extra homogeneous pair. Fix the areal gauge and angular scale of that reduction. The residual origin of $\theta$ will disappear from all readings. Angle brackets mean a normalized average over $\theta$. All log readings use one declared reference, $t=1$. No reading counts seconds.

The exact vacuum equations give

$$
 P_{tt}+t^{-1}P_t-P_{\theta\theta}=0,\quad
 \lambda_t=t(P_t^2+P_\theta^2),\quad
 \lambda_\theta=2tP_tP_\theta.
$$

The wave equation makes the last two equations compatible. They give a single-valued periodic $\lambda$ up to one reference constant precisely when $\langle tP_tP_\theta\rangle=0$. This integral is conserved by integration by parts. In particular the longitudinal geometry is sensitive to quadratic wave power.

There is already a useful statement for the *whole classical* longitudinal reading. Put $\tau=\log t$ and $D=\partial_\tau\langle\lambda\rangle$. The quotient-direction line element per unit angle has mean logarithm $(\langle\lambda\rangle-\tau)/4$. The vacuum equations imply

$$
 D=\langle P_\tau^2+t^2P_\theta^2\rangle,\qquad
 \partial_\tau D=2t^2\langle P_\theta^2\rangle.
$$

For any smooth inhomogeneous solution $D$ is strictly increasing. If the derivative vanished on an interval, all nonconstant spatial modes and their velocities would vanish there and hence everywhere. Thus two clocks $\langle\lambda\rangle-s_i\tau$ turn once each whenever both $s_i$ lie strictly between the endpoint limits of $D$. Distinct $s_i$ prevent simultaneous turns. Quantization of this unfiltered reading would require control of products of fields and of noncommuting readings. We will use a finite set of mode contributions for the quantum clocks.

## Which part of the metric is kept?

In CCM units take $\hbar=1$, $\phi=\sqrt p(P+\log(pt))$ and $\Pi=t\phi_t$. The remaining momentum condition is $\int \Pi\phi_\theta\,d\theta=0$. The true reduced Hamiltonian density in these variables is $(\Pi^2+t^2\phi_\theta^2)/(2t)$. The mean of the metric reconstruction in CCM Eqs. 2.1–2.2 gives

$$
 p\langle\lambda\rangle=\mathrm{constant}+
 \langle\Pi\phi+\Pi^2+t^2\phi_\theta^2\rangle
 -2\sqrt p\,\langle\phi\rangle+p\log t .
$$

Equivalently differentiate in $\tau$ using $\Pi_\tau=t^2\phi_{\theta\theta}$ to recover $pD$. Each positive spatial harmonic contributes independently to this *mean*. Local metric reconstruction also includes cross terms. Observers require a complete angular survey on a slice and the field rate relative to areal change.

Let $\phi_n,\Pi_n$ denote the real pair of harmonics with wave numbers $\pm n$, for $n>0$. In terms of the independent constant mode amplitudes $a_{+n},a_{-n}$,

$$
 \phi_n=\frac{H_0^{(2)}(nt)}{\sqrt8}
       (a_{+n}e^{in\theta}+a_{-n}e^{-in\theta})+\mathrm{c.c.},
 \qquad \Pi_n=t\partial_t\phi_n.
$$

The two complex amplitudes are recovered from $\phi_n,\Pi_n$ by the Hankel Wronskian. Translation multiplies them by opposite phases. With this normalization the residual constraint is proportional to $\sum_{n>0}n(|a_{+n}|^2-|a_{-n}|^2)=0$. For $x=nt$ abbreviate $H_j=J_j(x)-iY_j(x)$ and define

$$
 d(x)=\frac{x^2}4(|H_0|^2+|H_1|^2),\quad
 F(x)=d(x)-\frac{x}4\operatorname{Re}(H_0\overline H_1),\quad
 G(x)=\frac{x^2(H_0^2+H_1^2)-xH_0H_1}4 .
$$

Multiplying the Fourier components and retaining the zero harmonic gives exactly

$$
 B_n:=\langle\Pi_n\phi_n+\Pi_n^2+t^2(\partial_\theta\phi_n)^2\rangle
 =F(nt)I_n+2\operatorname{Re}[G(nt)a_{+n}a_{-n}],
 \qquad I_n=|a_{+n}|^2+|a_{-n}|^2.
$$

We use the first term. This is the whole contribution whenever either travelling amplitude in this harmonic vanishes. It can also be isolated from any data by evaluating the quadratic form first as measured and then with both recovered amplitudes multiplied by $i$, and averaging the answers. This is a specified calculation on the readings.

**Exact solutions.** Use $(|a_{+1}|^2,|a_{-1}|^2,|a_{+2}|^2,|a_{-2}|^2)=(2k,0,0,k)$, $k=1$ or $2$. The first two harmonics jointly carry zero total translation momentum, while removing the second violates periodicity. Other harmonics may be present with any smooth amplitudes of zero total translation momentum. Choosing finitely many suffices for smooth examples on all $0<t<\infty$. Together with the homogeneous data and the reconstructed $\lambda$ these are exact vacuum metrics. Individual travelling amplitudes can also vary continuously with the balancing relation retained.

## Two clock branches that cannot fail together

Define the two displayed readings by

$$
 A=I_1[F(t)-F(1)]+I_2[F(2t)-F(2)]-\tau,\qquad
 B=I_1[F(t)-F(1)]-\tfrac54\tau.
$$

The weights of the reference expansion and the Fourier filters are part of the detector definitions. The common reference does not determine the locations of the turns. From $H_0'=-H_1$, $H_1'=H_0-H_1/x$ one obtains

$$
 x F'(x)=d(x),\quad d'(x)=\tfrac{x}{2}|H_0|^2>0,\quad
 d(0+)=1/\pi^2,\qquad d(x)\sim x/\pi\quad(x\to\infty).
$$

The derivative formulas follow by substitution. Positivity uses the nonvanishing Bessel Wronskian. The limits follow from the [small argument](https://dlmf.nist.gov/10.7) and [large argument](https://dlmf.nist.gov/10.17) expansions. In the example $I_1=2k$, $I_2=k$. More generally $I_1>0$, $I_2\ge0$, $I_1+I_2<\pi^2$ suffice for the following conclusions.

Both speeds in $\tau$ increase strictly from negative to positive. Both hands have one minimum and read arbitrarily large values at either end of the areal range. Yet

$$
 \partial_\tau A-\partial_\tau B=I_2d(2t)+\tfrac14\ge \tfrac14.
$$

Consequently A turns first and B remains regular there. At B's turn, A is regular. The four open monotone branches cover every $t>0$. At least one hand has absolute speed at least $1/8$ everywhere. On a segment chosen with that lower speed, a reading uncertainty $\epsilon$ gives at most $8\epsilon$ in $\log t$ for fixed actions. If both readings are available, $A-B$ increases strictly and its inverse has error at most $4(\epsilon_A+\epsilon_B)$, with no orientation ambiguity. Each individual clock requires its direction to select a root. This bound concerns an area ratio, with no proper-time calibration implied.

## Quantum comparison on the constrained sectors

Use the CCM reduced quantization. The local gauge constraints have been solved classically. The residual rigid translation acts on Fourier modes and its self-adjoint generator, in units chosen above and up to an overall sign, is

$$
 \widehat C=\sum_{n>0}n(N_{+n}-N_{-n}).
$$

The kernel is selected by averaging the translation unitaries over the circle. All clock actions $\widehat I_n=N_{+n}+N_{-n}$ commute with this selection. The two calibrated number patterns above and any translation-neutral spectator state therefore lie in the physical Hilbert space. Restrict to their direct sum, with both signs of the two clock rates available. The homogeneous global pair and the field zero mode can be carried along. The normalization $p$ commutes with the field and is used in the reading of $t$ from orbit area. No normalizable sharp eigenvector of $\log p$ is required.

**Ordering and the direct metric control.** Symmetrize $\Pi_n\phi_n$, normal order in the indicated Hankel modes, and subtract the value at the reference for the change in each contribution. Before subtraction the operator is

$$
 :\widehat B_n(t):=F(nt)\widehat I_n+
 G(nt)a_{+n}a_{-n}+\overline{G(nt)}a^\dagger_{+n}a^\dagger_{-n}.
$$

Here $a$ denotes annihilation operators. The formula holds on the finite particle domain for each chosen harmonic. Averaging this expression with its conjugate by $\exp(i\pi\widehat I_n/2)$ cancels the pair terms. Equivalently measure $\widehat I_n$ and use $F(nt)\widehat I_n$. The latter defines the self-adjoint clock contribution and fixes which detector we mean. Averaging the outcome *distributions* of two different experiments would in general give another measurement. The raw operator at $nt=1$ connects $|N,0\rangle$ to $|N+1,1\rangle$ with amplitude $\sqrt{N+1}\,\overline{G(1)}$ and $|G(1)|>0.061$. These states have identical total translation charge. The raw reading therefore fails to preserve the one-direction sector even though the phase-independent contribution agrees with the full classical reading on the corresponding waves.

**Infinite degrees of freedom.** To transport the unmeasured field use the canonical variables $\xi=\sqrt t\,\phi$, $P_\xi=\partial_t\xi$. They obey $\xi_{tt}-\xi_{\theta\theta}+\xi/(4t^2)=0$. [CCM](https://arxiv.org/abs/gr-qc/0603006) construct unitary evolution of these data preserving the translation constraint. Using the unscaled field for the same fixed-coordinate unitary assertion would run into the [nonimplementability result of Torre](https://arxiv.org/abs/gr-qc/0206083). The Hankel basis used here is needed as a choice of oscillator coordinates on only the first three pairs, a finite canonical change. On the other modes keep CCM's representation. The Fourier pairs evolve separately. The rescaled spectator propagator $U_R(t,t_*)$ exists for each pair of positive endpoints after dropping the first two pairs, since removing finitely many terms preserves the Hilbert–Schmidt condition. It acts on the constrained spectators, including all $n\ge3$. A common choice of the phase of $U_R(t,t_*)$ with the same reference fixes compositions, using $U_R(t',t)=U_R(t',t_*)U_R(t,t_*)^\dagger$.

**Representing the reduced time constraint.** One can also parametrize this reduced theory and check the normalization of a crossing explicitly. This step reinstates one redundant parameter. It does not undo the earlier spatial gauge fixing. Use coordinates in which the clock amplitudes are constants of motion and the spectators are in their Schrödinger representation. At a fixed value of $\tau$ this is a change of picture on finitely many oscillator pairs. On $L^2(\mathbb R,d\tau;\mathcal H)$, with $\mathcal H$ the clock and spectator space before translation selection, put

$$
 (W\Psi)(\tau)=(1\otimes U_R(e^\tau,t_*))\Psi(\tau),\qquad
 \mathcal C_\tau=W(-i\partial_\tau)W^\dagger.
$$

This is self-adjoint on $W H^1(\mathbb R;\mathcal H)$ and commutes strongly with the residual translation generator because the propagator does. Where the Schrödinger derivative exists it is $-i\partial_\tau$ plus the spectator Hamiltonian in $\tau$. This definition avoids postulating a common differentiability domain for the unbounded field generators. On the dense image under $W$ of vector-valued Schwartz functions, averaging over the time constraint picks out the zero Fourier fiber in the $W^\dagger$ picture, with a common normalization. Averaging translations independently gives exactly the kernel above. The corresponding generalized physical histories have the form $W\psi$ for constant vectors $\psi$ in that kernel, with its ordinary norm.

In this representation the clock $i$ is multiplication by $c_i(e^\tau;\alpha)$ on each occupation block. To compare once at a specified regular reading $c$, use the absolute crossing speed on the indicated branch, as in [Faddeev–Popov normalization of relational frames](https://arxiv.org/abs/2610.28732). Here an ordinary change of variable proves the required identity. For a bounded continuous family of spectator effects $E(\tau)$ and history $\Psi=W\psi$, in one block,

$$
 \int_b d\tau\,|\partial_\tau c_i|\,
 \delta(c_i(e^\tau;\alpha)-c)
 \langle\Psi_\alpha(\tau),E(\tau)\Psi_\alpha(\tau)\rangle
 =
 \langle\Psi_\alpha(\tau_i),E(\tau_i)\Psi_\alpha(\tau_i)\rangle,
 \qquad \tau_i=\log t_i(c,b;\alpha).
$$

The delta denotes the limit of normalized bins fully inside the branch's reading range. For the identity effect the right side is just the sector weight. Summing over both branches would count two crossings where both exist. Dropping the speed instead weights even a single branch by the reciprocal speed, generally changing the relative occupation probabilities. At a turn use the other clock. Thus with this *crossing* prescription the branch restriction of the histories gives precisely the maps below. A random sample uniform in $\log t$ followed by display selection asks another experimental question.

**Maps on overlaps.** Keep the clock modes in their conserved amplitude coordinates, and use the spectator Schrödinger description at the selected event. Let $\alpha$ be the retained clock occupations. For clock $i$, display $c$ and orientation $b$, let $t_i(c,b;\alpha)>0$ be its unique root on that open branch. On precisely the sectors where the root exists set

$$
 S_{i,c,b}=\bigoplus_{\alpha}
 \mathbf1_{\alpha}\otimes U_R(t_i(c,b;\alpha),t_*).
$$

A sector-dependent branch is allowed when the registered branch differs with the measured action. On a common set of sectors the switch from one description to another is $S_j S_i^\dagger$. It is unitary there and the switches compose exactly on triple overlaps. The spectator observables at the new event really evolve through the indicated areal interval, which can differ by sector. If the target is the *same* clock-conditioned question, conjugate its effect by the same switch. Cyclicity of the trace then preserves its probability for every density matrix supported on the common domain. Products of matched effects and instruments transform the same way. One cannot discard sectors on one side and compare with the original probability on the other.

For an observer who records $\alpha$, the operational calculation uses the matching conditioned blocks, with mixture weights given by the observed sector probabilities. If $\alpha$ remains coherent the direct sum defines a controlled unitary. Determining physical off-diagonal phases would require a specified coherent instrument. The prediction below uses only diagonal sectors. The construction is a relational description at fixed values of internal clocks, not a distribution of random times from an unspecified sampling rule.

## An independent reading that fails on the wrong branch

Prepare the third harmonic in its two-mode Hankel vacuum and take neutral spectator states for the remaining waves. On each copy let the observers ask whether

$$
 |Z_3|^2>1/50,\qquad
 Z_3=\langle\phi e^{-3i\theta}\rangle=
 f_3(t)a_{+3}+\overline{f_3(t)}a^\dagger_{-3},
 \qquad f_3(t)=H_0^{(2)}(3t)/\sqrt8 .
$$

This reads the power of a Fourier component of the log ratio of the two orbit lengths, including the indicated $p$ calibration. Rotating the unknown origin of $\theta$ changes only its phase. The operator $Z_3$ itself carries translation charge. Its real and imaginary quadratures commute, and the radial spectral projector commutes with the translation constraint. To calculate its probability, use the unconstrained vacuum on this pair and then restrict the invariant effect to the physical space. The two quadratures are independent zero-mean Gaussians of variance $|f_3|^2/2$ by the vacuum characteristic function. The requested probability is therefore

$$
 \mathcal P(t)=\exp\!\left[-\frac{8}{50|H_0^{(2)}(3t)|^2}\right].
$$

There is no fitted frequency or probability. Clock weights, vacuum, normalization and threshold are inputs. These are calculated values for this quantum model.

| $k$ | A turn | B turn | B branch matching increasing A at zero | $\mathcal P$ on match | Other B zero | $\mathcal P$ on other branch |
|---:|---:|---:|---|---:|---:|---:|
| 1 | 0.705359 | 1.904356 | decreasing | 0.466171 | 3.223412 | 0.087721 |
| 2 | 0.257207 | 0.875078 | increasing | 0.466171 | 0.760463 | 0.557253 |

The matching event is $t=1$ in each case. Selecting B's increasing zero in both preparations gets only the second right. Away from the calibration point the increasing A reading $1/2$ gives $t=1.841786$ and $1.278805$ for $k=1,2$, with probabilities $0.248054$ and $0.378434$. The [replay](gowdy.py) (run `python3 -IBS gowdy.py` here) independently inverts B on these two events and compares the probability. It also checks the global integrability control, the angular formula and the pair term. For a further control it compares the weights of the two sectors with and without the crossing factor. The analytic monotonicity and overlap statements do not depend on numerical root finding.

**Scope of the comparison.** This conditional solution uses completely specified gravitational observables on the reduced model. A microscopic use of the result would require the same observers to establish an areal ratio, wave actions, the reference normalization, the selected branch and the neutral third-harmonic instrument. It supplies no evidence that the repair law realizes those hypotheses. The general nonlinear problem with local constraints and without a common global areal description remains open.
