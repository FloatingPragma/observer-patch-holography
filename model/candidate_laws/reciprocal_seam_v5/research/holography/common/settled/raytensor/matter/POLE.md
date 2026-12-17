# The central gravity comparison at finite drive

**2b · Conditional theorem.** Two compact Einstein–scalar solutions agree on the [first-order reconstruction](../COMPLETION.md) of a sharp ray. At the central event they predict different **finite** responses of clocks and small areas. In the [original solution](NONLINEAR.md) the difference between squared energy and squared flux readings is strictly positive. In the second solution it vanishes. Neither conclusion requires integrating a time evolution away from the initial sphere.

**2a · Input.** Use the [registered source](README.md#2a--what-the-receivers-compare) compared by H, D and B on v5 World, fork 204, Level 202 job `20261216-v5-r13952-02`, shot 0, [manifest](../../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. The archive fixes the opening. [Counts](../receipt.json) are simulated follow-ups. The sharp calibration is $u=(3/5,4/5,0)$, with $|u|=1$. Write $x=\epsilon K$, $K=4\alpha/7$ for the signed dimensionless amplitude including the proposed source conversion. The calculation below uses the **ideal** sharp preparation and conversion, without assigning clock measurements to those activation counts.

[Exact arithmetic](pole.py) · [Independent checks](test_pole.py) · [Constraint moments](MOMENT.md) · [Finite-distance relay test](FOCUS.md)

## What each observer measures

Use unit de Sitter radius, signature $(-+++)$. At O, use a unit timelike normal $n$ and its orthonormal rest frame. These measurements require a local smooth metric, calibrated proper rods and clocks, and matched events. Compare observers who cross O with the [specified relative boosts](../../scopes/Window.lean). Two independent normalized deficits are available.

* **Clock.** A freely falling emitter with a parallel frame sends neighbouring pulses labelled by its own proper time. For each outgoing direction hold the pencil area per emitted solid angle fixed at $r^2$. Write $N$ for the ratio of proper reception interval to emission interval. Then
$$
 C_n=3\lim_{r\to0}\frac{\overline{N^2}+r^2-1}{r^2}
      =(\operatorname{Ric}-3g)(n,n).
$$
* **Area or volume.** Use the spatial exponential of the emitter's rest plane through O. Write $A_n(\ell)$ for the area of its geodesic ball at fixed proper volume $4\pi\ell^3/3$, and $V_n(\ell)$ for volume at fixed proper radius $\ell$. With the corresponding de Sitter references,
$$
 D_n=-\frac{15}{4\pi}\lim_{\ell\to0}\frac{A_n(\ell)-A_{\rm ref}(\ell)}{\ell^4}
 =-\frac{45}{4\pi}\lim_{\ell\to0}\frac{V_n(\ell)-V_{\rm ref}(\ell)}{\ell^5}
 =(G+3g)(n,n).
$$
For positive $D_n$ the small volume at fixed radius and the area at fixed volume both decrease. These are different experiments. The sign presumes the reference and the indicated normal.

**Proof of the first identity.** Normalize the affine tangent $k=n+e$ at O for unit direction $e$. Vary the time of emission and parallel transport the initial direction. The variation field along the ray has initial value $n$ and derivative zero. In a parallel frame the Jacobi equation gives squared clock rate $1+\lambda^2 R(n,e,n,e)+O(\lambda^3)$ at fixed affine parameter $\lambda$, with the sign convention $R(n,e,n,e)=-1$ in de Sitter space. The two angular Jacobi fields start as $\lambda$ times orthonormal transverse vectors with corrections $O(\lambda^3)$. Thus $r=\lambda+O(\lambda^3)$, also after differentiating the correction with respect to the emission event. At fixed area the added velocity is $O(r^3)k$, leaving the quadratic coefficient unchanged. Averaging uses $\overline{e_i e_j}=\delta_{ij}/3$. This proves the exact small-cone identity at arbitrary field amplitude. Six axial directions suffice in this limit. At finite radius the [angular and drift qualifications](../cone/CONSTRAINT.md) apply.

**Proof of the second identity.** The indicated spatial surface has zero extrinsic curvature at O by normal coordinates. Its intrinsic scalar curvature $S$ there is $2G(n,n)$ by the Gauss equation. On another slice subtract $(\operatorname{tr}k)^2-|k|^2$ from $2G(n,n)$ to obtain $S$. Spatial angular Jacobi fields give area density $\rho^2(1-\rho^2\operatorname{Ric}^{(3)}(e,e)/6+O(\rho^3))$ at geodesic radius $\rho$. Integrate first over bearings and then over radius. Area and volume have relative corrections $-S\rho^2/18$ and $-S\rho^2/30$. Reverting the volume gives $\rho=\ell+S\ell^3/90+O(\ell^4)$, leaving $-S\ell^2/30$ for the area at fixed volume. Subtract $S_{\rm ref}=6$ to obtain the stated limits.

These arguments are local and geometric. They do not assume a source equation. The [ten-direction Lean implication](../cone/Cone.lean) applies also to these finite deficits with $6H_n=C_n$. In four dimensions the two underlying tensors are trace reversals. For trace-free response their normal contractions agree.

The [vacuum test](VACUUM.md) gives the corresponding raw comparisons before assigning a radius. [One cone alone](SHELLS.md) cannot replace the clock comparison. The [paired entropy proof](BALANCE.md) adds a third calibration of both local field coefficients.

## Exact central prediction

At the north pole O use the [original branch](NONLINEAR.md). Write $w_*=w(O)$ and use the measured metric $g=e^{-\phi/2}\hat g$. On the initial sphere $y=(v,s)$, $z=u\cdot v$, the data are $\phi=xsz^2$ and $\hat n\phi=2xw^{-6}sz$. At O both $\phi$ and $d\phi$ vanish. Thus $\operatorname{Ric}(\hat g)=3\hat g$ and $\hat\Box\phi=U'(0)=0$ there. The conformal Ricci formula gives exactly at O
$$
 J=G(g)+3g=\operatorname{Ric}(g)-3g=\tfrac12\hat\nabla^2\phi .
$$
No connection term survives in the Hessian. A unit spatial direction is $w_*^{-2}$ times its round representative. The spatial entries of $J$ are therefore $x u_i u_j/w_*^4$. The normal derivative contributes a further $w_*^{-6}$ in the mixed entries. The wave equation supplies the remaining entry,
$$
 J_{00}=x/w_*^4,\qquad J_{0i}=x u_i/w_*^8,\qquad J_{ij}=x u_i u_j/w_*^4.
$$
These are entries of the **effective** response. The canonical scalar has zero nonvacuum stress at O. Its metric alone predicts zero there.

Write $Q_n=C_n=D_n$, $E=Q_0$ at rest and $M_i=4(Q_{+i}-Q_{-i})/15$ for opposite axial boosts $(5/4,\pm3e_i/4)$. Then
$$
 8(Q_{+i}+Q_{-i})=(25+9u_i^2)E,\qquad
 \boxed{E^2=x\,u\cdot M},\qquad
 E^2-|M|^2=x^2 w_*^{-8}(1-w_*^{-8}).
$$
The boxed comparison eliminates the unknown conformal scale. Only five of the seven readings enter it here since $u_3=0$. Use all seven to test flux in the third direction. Ten contractions also recover the remaining mixed spatial entries and predict the eleventh. For positive $x$ and $w_*>1$ the tensor is the sum of the opposite null outer products $(1,\pm u)^{\otimes 2}$ with positive weights $x(1\pm w_*^{-4})/(2w_*^4)$. All timelike contractions are positive, so both types of small-ball contraction follow. Reversing the signed source reverses the effect.

## A finite bound, and an alternative with the same tangent

Put $q=x^2$. For $|x|\le .01$ the [explicit contraction](NONLINEAR.md#an-explicit-interval-for-the-initial-data) and the [ray polynomial](MOMENT.md) give
$$
 |w_*-1-2q/1575|\le8q^2 .
$$
In particular $w_*>1$ throughout the punctured interval. Here are details to control the nonlinear remainder.

Use $a=.99$, $b=1.01$, $d=1/40$. Substitute $w_{\rm app}=1+q w_2$ in the contraction, solving the momentum equation at that input. The absolute coefficients of $w_2$ sum to less than $d$ after using $s^2z^4\le4/27$ in the last term. At O, $z=0,s=1$ give $w_2=2/1575$. In the notation of the unscaled ray, $|F|\le2/5$, $|dF|\le2$, $|P|\le1$. The first-order trace solution in $q$ is $-7z/48$. The lower Gram bound gives $\|d\tau\|_2\le(7/48)\sqrt{3/4}\,a^{-6}q<.135q$. Hence $\|\tau\|_\infty<.16q$ and $\|LW\|_4\le 2(2+\tfrac23 b^6\cdot .135)q<4.2q$ for nonzero $q$.

The entire order-$q$ Hamiltonian residual cancels. Taylor bounds on the remaining terms in the order of [the scalar residual](NONLINEAR.md#an-explicit-interval-for-the-initial-data) give the following $L^2$ bound divided by $q^2$,
$$
 60b^3d^2+\left(\tfrac23(.16)^2+16(.4)^4\right)b^5
 +18(.4)^2\,5b^4d+(4.2)^2a^{-7}+7da^{-8}+4d <20.08.
$$
Apply the inverse bound $1/4$ and divide by $1-.315$ for the fixed-point error. The [rational enclosure](pole.py) at the proposed $x=1/(189\pi)$, corresponding to $\epsilon=1/36,\alpha=1/(3\pi)$, is
$$
 8.02\cdot10^{-14}<E^2-|M|^2<8.33\cdot10^{-14}.
$$
This is a bound on the **model prediction** for the specified amplitude, in dimensionless curvature units squared. The nominal amplitude is supplied. It is not an experimental error bar.

**Breaking control.** Change only the freely specified initial momentum $P\mapsto b_0 P$ with $b_0=w_{b_0}(O)^4$ computed on the new solution. This prescription has an analytic solution near zero by the implicit function theorem, since at $x=0$ the conformal factor is one for every multiplier. It also has a solution at the proposed drive. For $b_0\in[.99^4,1.01^4]$, the same contraction works with $1.05|x|\le.01$, using that as the bound on both data amplitudes. The fixed point depends continuously on $b_0$. Its fourth power at O lies in that same interval, so it has a fixed point there. This change is of order $x^3$ in the initial velocity near zero. The new central response is exactly
$$
 J_{ab}=(x/w_{b_0}(O)^4)(1,u)_a(1,u)_b.
$$
It has $E^2-|M|^2=0$. The second branch changes the exact expansion measurement in [the original construction](NONLINEAR.md). It illustrates freedom in extending the same first-order data. Neither branch follows uniquely from the original records.

**Precision.** For errors at most $e$ in each of the seven normal readings, $|\Delta E|\le e$ and $|\Delta M|\le8\sqrt3 e/15=:f$. A bound on the squared comparison is $(2|\widehat E|+e)e+(2|\widehat M|+f)f$. Add angular, small-radius, boost and calibration errors before using it. Current v5 sign counts have no such precision as measurements of geometry. The larger [paired expansion comparison](NONLINEAR.md) and [clock and area test](../cone/README.md) can test the leading premise first.

Run from the RER root

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor.matter
.venv/bin/python -B -m "$m.pole"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_pole"
~~~
