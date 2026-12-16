# Which part of the source action do the readings fix?

**For a real pulse the E team can read the conserved price from its own signs. The measurements fix the kinetic weight on the part of the guide reached from the tap.** Two very short pulses already exclude every sum of nonnegative separate scores, even if the teams use different detectors. A joint comparison can be positive.

[Measurements](arm_action.json) · [Experiment](arm_action.py) · [Tests](test_arm_action.py) · [Finite bound in Lean](ArmAction.lean) · [Joint action](mark_limit.md#a-response-action-and-its-calibration) · [Three settings on E](single_stop.md)

## 2a · Two pulses suffice to test positivity

At the [same appointments](single_stop.md), E and D count and compare terminal signs on copies. They share a clock calibration of two continuing writes per sweep, N=960 sweeps per unit, with the earlier tap at sweep 360. Write e and d for the two unit tap profiles, \(e_j=F^{-j}e,\ d_j=F^{-j}d\) at 360, for the registered sweep F on one guide. Prepare
\[
 x_\pm=(e_0d_0\pm e_2d_2)/\sqrt{2}.
\]
Products denote the two guides. As in the [signed launch](mark_limit.md), the occupied branch is multiplied by a common hidden sign and −i before adding the unit blank. Normalize the whole preparation. Divide the measured means by the blank probability p, including all attempts. The price below is \(M/N\), in sweep units. Its scale is set by the ordered turn and the independent scan of sign agreements. It is the zeroth moment. The clock-weighted energy E in the gravity test is a different moment.

| Pulse | p | Sign scan | Joint signs | Equal kinetic weights on E | Derived E weights | Best positive control for the pair |
|---|---:|---:|---:|---:|---:|---:|
| One tap | 1/2 | .5 | .5 | .5 | .5 | .5 |
| Plus | 8/15 | .25 | .25 | .5 | .25 | .3232233 |
| Minus | 8/17 | .75 | .75 | .5 | .75 | .6767767 |

The calculations give the same prices at sweep 408. The joint and derived scores also agree with the sign scan for seven longer pulses at both appointments within \(10^{-10}\). These are simulated expectations. The discrimination threshold below includes errors in the blank division and in the reference price.

Consider a fixed positive score G on the E mark, including any fixed measurement with nonnegative weights. Let its diagonal entries on the two columns be a,b and its cross entry z. The D overlap has magnitude \(c=1/\sqrt8\) by the [two-step returns](../row_28/guide_current.md). Thus the two scores are
\[
 u,v=(a+b)/2\ \pm\Re(z\langle d_0,d_2\rangle),\qquad
 |v-u|\le 2c\sqrt{ab}\le c(v+u).
\]
A nonnegative blank score adds equally to both. The same proof works on D. Adding preserves the inequality, including positive combinations of local scores measured at different times. The target has contrast .5 at sum one. If each score is within ε of its target, \( (1-c)(.75-\epsilon)\le(1+c)(.25+\epsilon)\). Therefore
\[
 \boxed{\epsilon\ge (1/2-1/\sqrt8)/2=0.0732233\ldots}
\]
[Lean](ArmAction.lean) checks the steps from the Gram and spectator inequalities. Equality is possible on this pair. The control uses the effect \(|v_*\rangle\langle v_*|\) on E with \(v_*=(e_0+e^{-i\pi/4}e_2)/[\sqrt{2}(1+c)]\). Implementing that projection would need coherent access. The bound permits signed differences, nonlinear estimates and [coincidences](positive_counts.md). For instance the two blank rates alone distinguish this pair if its membership is given.

## 1 · Response action from the ordered turn

Here is the class in which a weight is forced. Keep the measured first step, \(F=BA,\ R=(F+F^\dagger)/2,\ S=(F-F^\dagger)/(2i)\). Consider actions between successive sweeps, with bounded self-adjoint kinetic weight W commuting with F on the E path. Carry the second guide as a column index in a basis transported by its own F. This removes its unitary from the evolution of the columns without changing any E statistics. Sum the following form over columns, with fixed endpoints,
\[
 I_W=\frac N2\sum_j \left(
 \langle x_{j+1}-x_j,W(x_{j+1}-x_j)\rangle-
 \langle (I-F)x_j,W(I-F)x_j\rangle \right).
\]
The variation gives \(W[(F+F^\dagger)x_j-x_{j+1}-x_{j-1}]=0\). Under a phase \(e^{-i\epsilon_j}\) the coefficient of \(\epsilon_{j+1}-\epsilon_j\) is \(-N\Im\langle x_j,W x_{j+1}\rangle\). On the measured branch \(x_{j+1}=Fx_j\) this is the conserved form \(-NSW\). The reversed branch would give the opposite sign.

**Existence.** Take \(W=4R\). This yields exactly the [E sign score](single_stop.md) on every compact real launch. The phase current agrees with that of the two-path action with unit kinetic weight. On the bulk line \(S=(\cos k-1)I/2\) at cell momentum k, so \(R^2=I-S^2\) vanishes only at k=π, a set of measure zero. Thus W is injective there, sufficient for the recurrence with a specified first step. No bounded inverse is used. The form is indefinite. On e its value is 2 and on the unit vector \((I-F)e\) it is −1, by the first two returns. The measured price on real paired pulses still equals a sum of squares.

## Why the bulk weight is unique on the tap

Require equality on **every real compact train** of paired taps on the bulk line. A fixed finite list of pulses cannot prove this uniqueness. Write \(F=e^{-i\theta}\), \(0\le\theta\le\pi\), with spectral projections Π. The difference from the displayed solution defines a real signed measure
\[
 \mu(B)=\langle e,\Pi(B) S(W-4R)e\rangle,\qquad
 |d\mu|\le(\|W\|+4)\sin\theta\,d\nu_e ,
\]
where \(\nu_e\) is the E spectral probability. Let \(c_n,s_n\) be the cosine and sine moments of μ. Polarizing two real taps requires \(\Re[B_n(c_n-i s_n)]=0\) for the D return \(B_n\). The [return series](../row_28/guide_current.md) gives \(B_1=(1-3i)/4\) and every \(B_n\) for \(n\ge2\) is a nonzero real multiple of \(1+i\). Hence
\[
 c_0=0,\qquad c_1=3s_1,\qquad c_n=-s_n\quad(n\ge2).
\]

Adapt the [D measure argument](../action_probe/difference.md) to the exceptional first lag. The ordinary convolution \(\mu*\mu\) on \([0,2\pi]\) has cosine moments \(c_n^2-s_n^2\). Only the first can survive, with value \(a=8s_1^2\). Averaging the convolution with its reflection about π gives the density \(a\cos x/\pi\), since polynomials in cos x approximate all continuous reflection-symmetric tests. Set \(L(t)=\int e^{-t\theta}d\mu\). Integrating this density against \(e^{-tx}\) gives
\[
 \frac{L(t)^2+e^{-2\pi t}L(-t)^2}{2}
 =\frac{a}{\pi}\frac{t(1-e^{-2\pi t})}{1+t^2}.
\]
Both \(L(t)\) and \(e^{-\pi t}L(-t)\) are \(O(1/t)\) as \(t\to+\infty\), since \(\sin\theta\le\min(\theta,\pi-\theta)\). Thus \(a=0\). Both real squares vanish for every positive t. Uniqueness of moments on a compact interval gives \(\mu=0\).

There is no E mass at either endpoint since \(S=0\) only at \(k=0\). Divide out S away from these endpoints and take limits. Every matrix element of \(W-4R\) between translates \(F^j e\) vanishes. This proves uniqueness of the compression to their closed span. The conclusion leaves multiplicities outside that span free. This analytic part uses the full bulk return series. The Lean result concerns the finite error bound.

## 2b · Which part can be used in gravity?

The result fixes a source action in a specified class and tests its calibration. It does not derive a microscopic action for repair, an absolute rest energy, an area response or a proper clock. The [crossed preparations](silent_pair.md) show why agreement of separate estimates must be checked against joint measurements. The [timed path](one_path.md) still requires a geometric observation on the same preparation.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.arm_action` from the research repository root.
