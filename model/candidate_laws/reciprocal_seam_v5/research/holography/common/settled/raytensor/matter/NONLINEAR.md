# An exact local Einstein–scalar family for the measured profile

**2b · Conditional theorem.** The [linear scalar and metric variations](README.md) are tangent to smooth solutions of the **nonlinear** Einstein–scalar equations. The Cauchy data cover the whole round three-sphere. For every fixed finite de Sitter time slab containing the initial sphere the solutions exist there for all sufficiently small amplitudes of either sign. The two opposite drives give an exact comparison of initial ruler ratios and local expansion rates. Its ratio cancels the nonlinear metric corrections, the amplitude and $\alpha$. For the sharp signal it is $-20\sqrt{109}/49$. With a shared fair polarization the ratio vanishes.

**2a · Input and limit.** D, B and H supply the [paired comparisons](PAIRING.md) on the v5 Level 202 opening, campaign 20261216-v5-r13952-02, shot 0, fork 204. The [manifest](../../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 is
~~~text
e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a
~~~
The [counts](../receipt.json) are simulated follow-ups. They constrain the coefficients used below. The compact continuation, action, ruler coupling, matched events and amplitude calibration are hypotheses. A mathematical Cauchy slice assigns no shared time zero to observers.

The formulas below use the original choice of scalar data. [Two other normalizations](BALANCE.md) have the same first-order response and change the exact finite ratios. [The reversal test](REVERSAL.md) works on any region of conformally matched pairs, independent of the original compact prescription.

## Field and data

Use unit radius and signature $(-+++)$. The canonical metric $\hat g$ and field obey
$$
 \operatorname{Ric}(\hat g)=d\phi\otimes d\phi+U(\phi)\hat g,\quad
 \Box_{\hat g}\phi=U'(\phi),\qquad U=3-9\phi^2+8\phi^4 .
$$
The background $g=-dt^2+\cosh^2t\,\gamma$ has $\phi=0$ and $\gamma$ the unit round metric on $S^3$. Write $(x,s)\in S^3\subset\mathbb R^3\times\mathbb R$ and
$$
 (Y,S)=(\sinh t,\cosh t\,x,\cosh t\,s),\quad
 A=\begin{pmatrix}1&m^t\\m&D\end{pmatrix},\quad
 \delta=\operatorname{tr}D-1,\quad K=4\alpha/7 .
$$
For one polarization $m=u,\ D=uu^t$. The proof also covers the [pair moments](PAIRING.md), including shared and independent fair choices. Define
$$
 H=S(Y^tAY-\delta/7),\qquad
 F=K s(x^tDx-\delta/7),\qquad P=2K s\,m\cdot x .
$$
The initial value and normal derivative of $KH$ are $F,P$. Under the antipodal map on the sphere $F$ is odd and $P$ even. Polarizing the [ambient identity](../REGION.md) gives $\Box_g H=-18H$.

Take $k=\tfrac12\mathcal L_N h$ with future unit normal $N$ and $\pi=N\phi$. In this convention the constraints are
$$
 R_h+(\operatorname{tr}_h k)^2-|k|_h^2=\pi^2+|d\phi|_h^2+2U,\qquad
 \operatorname{div}_h k-d\operatorname{tr}_h k=\pi\,d\phi .
$$
These agree with [Andréasson and Ringström, equations (1.23)–(1.30)](https://ems.press/content/serial-article-files/32132#page=13) with the Vlasov distribution set to zero.

Use the [conformal decomposition](https://arxiv.org/pdf/gr-qc/0610045#page=4) with vanishing freely specified transverse trace-free tensor. With derivatives and norms taken in $\gamma$, set
$$
 (LW)_{ij}=\nabla_iW_j+\nabla_jW_i-\tfrac23(\operatorname{div} W)\gamma_{ij},
 \quad
 h=w^4\gamma,\quad k=w^{-2}LW+\tfrac{\tau}{3}h,\quad
 \phi=\epsilon F,\quad \pi=\epsilon w^{-6}P .
$$
The scalar curvature is $w^{-5}(-8\Delta w+6w)$ and the divergence of the trace-free term is $w^{-6}\operatorname{div}LW$. Direct substitution with the sign and potential normalization above gives the two residuals
$$
 \begin{aligned}
 \mathcal H={}&-8\Delta w+6w+
 (\tfrac23\tau^2-2U(\epsilon F))w^5
 -(|LW|^2+\epsilon^2P^2)w^{-7}-\epsilon^2|dF|^2w,\\
 \mathcal M={}&\operatorname{div}LW-\tfrac23 w^6 d\tau-\epsilon^2P\,dF.
 \end{aligned}
$$

## Why the compact constraints admit this perturbation

Use pullback by the antipodal map to define parity, including on one-forms. Let $E$ span the four coordinate functions $x_1,x_2,x_3,s$. Seek even $w>0$, odd one-form $W$ orthogonal in $L^2$ to $dE$, and $\tau\in E$. Then $\mathcal H$ is even and $\mathcal M$ odd. At $\epsilon=0$ take $(w,W,\tau)=(1,0,0)$. The derivative in these three variables is
$$
 \mathscr B(a,Z,b)=
 \big(-8(\Delta+3)a,\;\operatorname{div}LZ-\tfrac23db\big).
$$

* The scalar kernel on the full sphere is $E$, by the spectrum $-\ell(\ell+2)$. It has no even component.
* The vector operator is self-adjoint elliptic with quadratic form $-\|LZ\|_2^2/2$. Its kernel consists of the conformal Killing fields. To see the parity split, write $\mathcal L_Z\gamma=2f\gamma$. The scalar-curvature variation gives $0=-4(\Delta+3)f$. Since $\nabla^2 f=-f\gamma$, $Z+\nabla f$ is Killing. The six rotations exhaust the Killing fields, as value and skew derivative at one point determine such a field. Rotations are even and the four gradients $dE$ odd.
* Consequently $\operatorname{div}L$ maps the chosen complement onto the odd complement of $dE$. The term $-\tfrac23db$ fills that missing subspace bijectively. No equation has been projected away.

Thus $\mathscr B$ is an isomorphism from the indicated $C^{j+2,\beta}$ spaces times $E$ to the even scalar and odd covector $C^{j,\beta}$ spaces, for $j\ge2$ and $0<\beta<1$, by elliptic solvability on a closed manifold. The residual is analytic near $w=1$. The analytic implicit function theorem gives a locally unique branch **in this ansatz**. Equivalently, start at $(1,0,0)$ and iterate $X\mapsto X-\mathscr B^{-1}(\mathcal H,\mathcal M)(X,\epsilon)$. The derivative in $X$ vanishes at the base point, so a small closed ball is invariant and contracting for small $|\epsilon|$. This gives a convergent specification of the full data. Elliptic regularity gives smoothness. Uniqueness and the even potential imply
$$
 w=1+O(\epsilon^2),\qquad W,\tau=O(\epsilon^2),
$$
all three even in $\epsilon$. For $m=0$ one may take $W=\tau=0$ identically.

**A check on the obstruction.** The lapse and shift kernels of the adjoint linearized constraints at the equator are the four first harmonics and the six Killing fields. Indeed the equations are $\nabla^2 f-(\Delta f+2f)\gamma=0$ and $\operatorname{sym}\nabla Z=(\operatorname{div}Z)\gamma$. The second-order source $P^2+|dF|^2-18F^2$ is even and $P\,dF$ odd, so all ten integrals vanish. The argument above solves the full constraints beyond this necessary check. Arbitrary scalar tangents need not pass it. With $F=1+x_1$, $P=0$ the first source has mean product $-9$ with $x_1$. No twice differentiable solution curve with zero first metric and extrinsic-curvature derivatives can then have those scalar data.

The additional four **gradient** projections in the conformal equation require care. If $\tau=\sum b_j y_j$ for $y=(x,s)$, its exact equation is
$$
 \sum_j \langle w^6\,dy_i\cdot dy_j\rangle b_j
 =-\tfrac32\epsilon^2\langle P\,dF\cdot dy_i\rangle ,
$$
where brackets denote round averages. The Gram matrix is positive and starts at $3I/4$. For $D=uu^t,m=u$, the [independent moment check](test_constraints.py) gives
$$
 \tau=\epsilon^2 K^2\,\frac{8-57|u|^2}{336}\,u\cdot x+O(\epsilon^4).
$$
For the sharp ray the coefficient is $-7/48$. Setting constant trace would fail this construction for the ray. The [polynomial checks](constraints.py) use amplitude $\epsilon K$.

## An explicit interval for the initial data

For the pair class $|m|\le1$, $\|D\|_{\rm op}\le1$, $|\delta|\le2$, **$|\epsilon K|\le1/100$ suffices for the full constraints**. For example, this covers the proposed drive $|\epsilon|=1/36$ at $\alpha=1/(3\pi)$, without giving a lifespan for that particular drive. Here are bounds for a direct iteration. All norms use round probability measure.

Put $B=-8(\Delta+3)$ on even functions and $\mathcal P=-\operatorname{div}L$ on the odd complement above. Two inverse bounds are
$$
 \|B^{-1}f\|_\infty\le\tfrac14\|f\|_2,\qquad
 \|LW\|_4\le2\|\mathcal P W\|_2 .
$$
Indeed the squared first norm is bounded by $64^{-1}\sum_{j=1,3,5,\ldots}j^2/(j^2-4)^2$. The diagonal sum of squared orthonormal harmonics of degree $j-1$ is constant by rotation invariance and equals the multiplicity $j^2$. Bound the terms from $j=3$ by $(9/5)^2j^{-2}$.

For the vector bound the four ambient components of $W^\sharp$ are even and have zero mean by $W\perp dE$. Their summed gradient energy is $\|\nabla W\|_2^2+\|W\|_2^2$ by the sphere embedding. The even spectral gap 8 now gives $\mathcal P=-\Delta-2+\tfrac13 d d^*\ge5$ in quadratic form, with rough Laplacian and $d^*=-\operatorname{div}$. Thus $\|LW\|_2^2\le(2/5)\|\mathcal P W\|_2^2$. Commuting derivatives on the round sphere gives $\Delta LW=L\Delta W+4LW$ (the extra terms before symmetrizing $\nabla_iW_j$ are $2\nabla_iW_j+2\nabla_jW_i-2\gamma_{ij}\operatorname{div} W$). Consequently
$$
 \|\nabla LW\|_2^2
 =2\langle\mathcal P W,(-\Delta-4)W\rangle
 \le 2\|\mathcal P W\|_2^2 .
$$
Here $\langle\mathcal P W,d d^*W\rangle=\tfrac43\|d d^*W\|_2^2-4\|d^*W\|_2^2\ge0$ by the first spectral gap 3. Apply the [sphere inequality, equation (1)](https://www.ceremade.dauphine.fr/~dolbeaul/Preprints/Fichiers/DEKL2012-9.pdf#page=1) with $d=3,p=4$ to $|LW|$, using $|\nabla(|LW|)|\le|\nabla LW|$.

Set $q=(\epsilon K)^2\le10^{-4}$. Keep $w$ in the closed even continuous ball $\|w-1\|_\infty\le .01$. First solve the Gram system and then the momentum equation on the complement. Since $|\epsilon F|\le2\sqrt q$, $|\epsilon P|\le\sqrt q$, $|\epsilon\,dF|\le3\sqrt q$, the following bounds apply. The second column bounds the indicated norm, the third its field's Lipschitz constant in $w$ with that output norm.

| Quantity | Bound | Lipschitz bound |
|---|---:|---:|
| $\lVert d\tau\rVert _2$ | $5q$ | $34q$ |
| $\lVert \tau\rVert _\infty$ | $6q$ | $40q$ |
| $\lVert \mathcal P W\rVert _2$ | $7q$ | $46q$ |
| $\lVert LW\rVert _4$ | $14q$ | $92q$ |

For the first row divide $9q/2$ by $.99^6$. Differencing the Gram systems costs at most a further factor $6(1.01)^5/.99^6$. The second row uses $\|\tau\|_\infty=2\|d\tau\|_2/\sqrt3$. For the third apply the product rule to $\tfrac23 w^6d\tau$. The fourth follows from the inverse estimate.

Write $\mathcal H=B(w-1)+N(w)$. For clarity $N$ consists of
$$
 -6[w^5-1-5(w-1)]
 +[\tfrac23\tau^2+18(\epsilon F)^2-16(\epsilon F)^4]w^5
 -[|LW|^2+(\epsilon P)^2]w^{-7}
 -|\epsilon\,dF|^2 w .
$$
With $a=.99,b=1.01$ the summed $L^2$ bound is
$$
 6(b^5-1-5(b-1))+(72q+280q^2)b^5+(q+196q^2)a^{-7}+9qb<.015.
$$
The Lipschitz bound is below $1.26$ by summing
$$
 30(b^4-1)+320q^2 b^5+5(72q+280q^2)b^4
 +2576q^2 a^{-7}+7(q+196q^2)a^{-8}+9q .
$$
Hence $w\mapsto1-B^{-1}N(w)$ stays in the ball and contracts by at most $.315$. Starting at one gives a uniform error at most $.01(.315)^j$ after $j$ iterations. For continuous $w$ the momentum solve gives $W\in W^{2,p}$ for every finite $p$. The scalar solve gives the same regularity for the fixed point. Embedded first derivatives are Hölder continuous, so elliptic bootstrapping gives smooth data. This coincides with the implicit branch near zero. Each such datum admits a local spacetime development. The numerical bound controls the initial problem only.

## Spacetime development

Fix any compact time interval containing $0$. Smooth local existence and Cauchy stability apply on the whole interval for sufficiently small $|\epsilon|$. See [Ringström, chapters 14–15](https://ems.press/books/esi/66/contents) and the compact-interval statement in [Andréasson and Ringström, Theorem 1.34](https://ems.press/content/serial-article-files/32132#page=20). To satisfy even the latter paper's convention on the potential at field coordinate zero, use $\varphi=\phi-3/4$ and $V(\varphi)=U(\varphi+3/4)$. Then $V(0)=15/32$, $V'(0)=0$, $V''(0)=36$. The background under consideration remains $\varphi=-3/4$. Only finite-time Cauchy stability is used.

For the tangent choose wave-map gauge relative to $g$ with initial lapse one and shift zero. The gauge equations fix their initial derivatives smoothly from the metric data. The approximate solution $(g,\epsilon KH)$ has initial error and reduced equation residual $O(\epsilon^2)$ in every fixed smooth norm. Indeed $U'(0)=0$, the kinetic stress is quadratic and the linear scalar equation holds. In a first-order hyperbolic reduction subtract this approximate solution. The principal coefficients are those of the exact solution. The remaining coefficient differences multiply fixed bounded derivatives of the approximation. The Sobolev energy estimate at any fixed sufficiently high order gives
$$
 E(t)\le C_I\big(\epsilon^2+\big|\int_0^t E(r)\,dr\big|\big)
$$
for the norm of the difference on the slab, with uniform coefficients by high-order Cauchy stability or the same estimate under a smallness bootstrap. Gronwall gives $\hat g_\epsilon=g+O_I(\epsilon^2)$ and $\phi_\epsilon=\epsilon KH+O_I(\epsilon^2)$. This argument for the derivative avoids assuming differentiability of a solution map at the same low Sobolev order. The exact constraints propagate. Uniqueness in the common gauge gives $\hat g_{-\epsilon}=\hat g_\epsilon$ and $\phi_{-\epsilon}=-\phi_\epsilon$.

In the stipulated observer metric $g_{\rm obs}=e^{-\phi/2}\hat g$ this gives
$$
 \dot g_{\rm obs}=-KHg/2,\qquad
 \delta(G+3g)_{\rm obs}=\tfrac{4\alpha}7 T_A,\quad
 T_A=\tfrac12(\nabla^2-g\Box-3g)H .
$$
For $Q=Y^tAY$, add the Lie derivative by $[(1-\alpha)Q/7+\alpha\delta/49]\nabla S$ to recover the [mixed representative](../COMPLETION.md). Cut-dependent centring is an additional relabeling. The canonical field equations are exact. The displayed curvature equality with the original signed tensor is a first variation.

## A finite prediction from the same comparison

In the common, unshifted initial chart, compare a tangent ruler at fixed $y=(x,s)$ under opposite equal drives with its vacuum reading. Write these length ratios as $\Lambda_\pm$, and let $\Theta_\pm$ be the initial normal congruence's fractional volume rate per local proper time in unit-radius units. Conformal scaling gives **exactly**
$$
 \Lambda_\pm=w^2e^{\mp\epsilon F/4},\qquad
 \Theta_\pm=e^{\pm\epsilon F/4}
       \left(\tau\mp\frac{3\epsilon P}{4w^6}\right).
$$
Thus for $r=\Lambda_+/\Lambda_-$,
$$
 -2\log r=\epsilon F,\qquad
 -\tfrac23(\Lambda_+\Lambda_-)^{3/2}
  (\sqrt r\,\Theta_+-\Theta_-/\sqrt r)=\epsilon P .
$$
Both nonlinear corrections $w,\tau$ cancel. This needs independent matching of local rods and the initial normal observers. Advecting endpoints separately in different chart registrations would change the comparison.

At [pilot 55](README.md#2a--what-the-receivers-compare) take $v=(7,7,-7)/16$, $s=\sqrt{109}/16$. Here $-v$ denotes the opposite bearing at the **same** positive $s$. The rest contrast $C=-6v^tDv$ and the six axial unsigned double admissions $B_{\pm i}$ divided by squared filter gain give
$$
 \frac{\log r(v)+\log r(-v)}{2s}-\log r(0)
 =\frac{\epsilon\alpha}{21} C,\qquad
 P(v)=2Ks\,m\cdot v,\quad m_i=\tfrac4{15}(B_{+i}-B_{-i}).
$$
The second identity follows by differencing $A(n,n)$ for the two normals $(5/4,\pm3e_i/4)$. For the sharp preparation and $\alpha=1/(3\pi)$, the predicted first comparison per $\epsilon$ is $-.011333\pm.000224$ from the count estimate. The expansion comparison per $\epsilon$ is $+.048465\pm.000016$. A shared fair sign has the same $F$ as the sharp ray but $P=0$. The independent fair control predicts zero for both contrasts.

To reproduce the second estimate, read the sharp frames 1 through 6 of [the count table](../receipt.json). Each $B_j$ is the unsigned pair count divided by $N_j d_j^2$. Weight in order by $c_j=(7/60)(+1,-1,+1,-1,-1,+1)$. This gives $m\cdot v=.61251505\pm.00019108$. For the independent fair input it gives $.00001993\pm.00019108$. The Bernstein width is $\sqrt{60\sum_j c_j^2\min(1,2d_j)^2/(N_jd_j^4)}+20\max_j |c_j|/(N_jd_j^2)$, using the pass bound for each independent double offer. Union exception for the two extra estimates is at most $4e^{-30}$. The first estimate uses the [rest interval](result.json). These are sampling errors on the inputs. Neither comparison was measured with independent rulers or freely running clocks.

**A finite bound on the sum.** The [complementary expansion sum](MOMENT.md) reads $Z=(\sqrt r\,\Theta_++\Theta_-/\sqrt r)/2=\tau$. For the sharp ray, rotations fixing $u$ and reflection of $s$ preserve the constraint sources and the iteration. Uniqueness keeps the Gram projection in the $u$ direction. With $z=u\cdot x$ this gives
$$
 Z=-\frac7{48}q z\ \frac{3/4}{\langle w^6(1-z^2)\rangle}.
$$
The last factor lies in $[1.01^{-6},.99^{-6}]$ since $\langle z^2\rangle=1/4$. For $\epsilon=1/36$, $\alpha=1/(3\pi)$ and the ideal sharp $z=49/80$, this guarantees $-2.692\cdot10^{-7}<Z(v)<-2.386\cdot10^{-7}$ on the initial slice. This bound uses the exact prepared polarization and the mathematical drive assignment. It does not use a truncated expansion in the drive.

**A comparison free of the drive calibration.** Divide the expansion combination $\epsilon P(v)$ by the three-station log-ratio combination above, wherever nonzero. At fixed unit radius this predicts
$$
 \frac{24s\,m\cdot v}{C}
 =-\frac{20\sqrt{109}}{49}
 \quad\text{for the sharp ray}.
$$
The input intervals give $[-4.364,-4.192]$. The shared fair preparation instead gives zero, and the independent fair preparation has a vanishing denominator. Both drives must be opposite with the same magnitude, but neither $\epsilon$ nor $\alpha$ needs to be known separately. The prescribed profile, measured-metric rule, normalization of local duration and event matching still matter.

No uniform amplitude over infinite time follows. The reference sits at an unstable maximum. The construction does not fix $\alpha$, certify a specific drive over a prescribed time slab, identify a signed shutter with $\epsilon$, derive an entropy functional or prove a nonlinear gravitational response in the recorded World.
