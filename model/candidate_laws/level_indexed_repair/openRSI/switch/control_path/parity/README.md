# Two arm memories with different entropies

**2a · [PC-090294](https://openrsi.foundation/openrsi-physics/commons/p/PC-090294/) · Partial result.** Two laboratories independently choose a fair bit, L or R, and each sends out a memory of that choice. A reader receives both memories. How much information about whether the choices agree can survive? For the family below the information is at most **3.5109 times the product** of the two individual mutual information values, measured in nats. We give the optimal constant and prove the conjectured conditional entropy bound on this family, allowing unequal input entropies and independent mixtures.

The motivation comes from the [four-reader experiment](../CALIBRATION.md) on level-indexed repair v0.1. A marks each comparison by its receipt from P. U and W share their last doors. The books give the conditional mixture weights for B's exit E and arms L and R. The proposed detector treats an exit as perfectly distinguishable and has the same conditional output entropy on the reference, four and nine sweeps. Those are **additional hypotheses**. We give the reader the detector outputs alone. Access to B's book would disclose the doors. The qubits, independent fair preparations and entropy calibration are supplied for this mathematical question.

## Which channels are covered?

Use natural logarithms. Write $h$ for binary entropy, $b=\ln2$ and
$$
 t=\tfrac32(b-h(1/3))=(5\ln2-3\ln3)/2.
$$
Within one component the detector encodes the arms in a qubit. The exit occupies a separate block and can have entropy $x$. For an equiprobable mixture of the listed doors use $S_J$ for its output entropy. The [three-drive condition](../DISCRIMINATION.md) is $S_{LE}=S_{ER}=S_{LER}$. It forces both arm entropies to equal some $y$. We require **the exit to have at most as much entropy as either arm**, $0\le x\le y$. If the equal mixture of the arms has entropy $z$, the equality reads
$$
 b+(x+y)/2=h(1/3)+x/3+2z/3,\qquad z=t+(3y+x)/4.
$$
In terms of the memory alone the result covers any equal-spectrum pair of qubit outputs with
$$
 u=I(X;B)=z-y,\qquad \max(0,t-y/4)\le u\le t.
$$
Indeed $x=y+4(u-t)$ lies between zero and $y$. No exit is required in the parity experiment. This region includes a continuum of unequal-information partners and mixed noncommuting arm pairs. For example $y=0.2$ admits both $u=0.04$ and $u=0.08$ nats using the qubit parametrization below.

Each laboratory can also randomly choose a component and include its label as a readable flag. The flags are independent of both bits and of each other. The condition above holds **in each component**, and the values of $y$ can all differ. Such mixtures also meet the three-drive condition when the same flag probabilities are used on E, L and R. Equality only after averaging is a weaker hypothesis outside this result.

For two memories carrying $u,v$ nats respectively, put $J=I(X_1\oplus X_2;B_1 B_2)$. Define
$$
 F(u,v)=h(p+q-2pq),\qquad h(p)=u,\quad h(q)=v,\quad 0\le p,q\le1/2,\qquad
 G(u,v)=u+v-F(u,v).
$$
**Claim.** For the independent channels just specified,
$$
 J\le Cuv\le G(u,v),\qquad C=\frac{G(t,t)}{t^2}\in(3.5108,3.5109).
$$
Two pure components at $y=0$ attain both equalities. In the problem's bits, $s_1=1-u/b$ and $s_2=1-v/b$. Since $u,v\le t<b/2$, the claim gives the branch $s_1+s_2\ge1$ by subtracting $J/b$ from one. No result for general quantum memories is asserted.

[Ma's equal-entropy proof](https://github.com/OpenRSI-Foundation/physics-commons/issues/13364) covers the full range of isospectral qubits at equal conditional entropy and extends to flags with one common entropy. We use its [positive kernel argument, section 1](https://github.com/yuema137/physics-commons-tasks/blob/9e545f76284ded1575c6ab4e390ec3047518e340/results/pc-090294-pc-90294/xorcurve.md) below. The additional estimate here bounds the **ratio** of diagonal information to squared input information throughout this detector region. This lets the two components have different entropies. [Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/3048) study endpoint asymptotics in general dimension.

## Two reductions

**The second inequality.** $F$ is convex separately in each argument. For a direct proof set $H(x)=h((1-x)/2)$ and $c=1-2q$. The derivative of $F(H(x),v)$ with respect to its first argument is $c\,\operatorname{atanh}(cx)/\operatorname{atanh}(x)$. As $x$ increases from zero to one, the ratio of the two inverse hyperbolic tangents is nonincreasing. Indeed that ratio averages $c^{2k+1}$ with weights proportional to $x^{2k+1}/(2k+1)$ for $k\ge0$. Raising $x$ tilts the weights toward larger $k$ by an increasing likelihood ratio. This decreases the average by the nonpositive covariance of a decreasing and an increasing sequence. Since $H$ decreases, the stated convexity follows, with endpoints by continuity. Thus $G$ is separately concave and vanishes on both axes. Taking chords on $[0,t]$ in turn gives $G(u,v)\ge uv G(t,t)/t^2$.

**The first inequality.** We recall the kernel calculation to specify exactly where qubits enter. For channels $U,V$ with two equal-entropy qubit outputs each,
$$
 J(U,V)\le\sqrt{J(U,U)J(V,V)} .
$$
Equal entropy means equal Bloch length, so the midpoint and half-difference of the two Bloch vectors are perpendicular. Rotate each pair into the form
$$
 \rho_\pm=(I+\sqrt{1-d}\,Z\pm\sqrt{d q}\,X)/2,\qquad 0<d\le1,\quad 0\le q\le1 ,
$$
where $X,Z$ here denote Pauli matrices and $q$ is now a channel parameter. Use $\sqrt{1-d}=\tanh w$. In the two computational parity blocks of the product, the memories conditioned on the bit parity have the same form with parameters $w_1\pm w_2,q_1 q_2$. The block weights are $\cosh(w_1\pm w_2)/(2\cosh w_1\cosh w_2)$, independent of bit parity. Indeed the diagonal entries are proportional to $\exp(\pm(w_1\pm w_2))$, with a common off-diagonal magnitude proportional to $\sqrt{q_1 q_2}$.

For one such qubit pair with average $M$, its information equals
$$
 \int_0^\infty\ln\frac{\det(sI+M)}{\det(sI+\rho_+)}\,ds
 =\frac1{2\cosh w}\sum_{j\ge1}\frac{q^j}{j}K_j(w),\qquad
 K_j(w)=\int_0^\infty\frac{dr}{(1+2r\cosh w+r^2)^j}.
$$
The integral follows by integrating the scalar logarithms over the eigenvalues, using equal traces and the common output spectrum. The series follows by $r=2s\cosh w$ and the positive series for $-\ln(1-x)$, valid under the integral also at $q=1$ by monotone convergence. Thus each term for $J(U,V)$ is a positive factor times
$$
 \frac{q_1^j q_2^j}{\cosh w_1\cosh w_2}
 [K_j(w_1+w_2)+K_j(w_1-w_2)] .
$$
With $g(r)=e^{r/2}(1+e^r)^{-j}$, substitution gives $K_j(w)=\int_{\mathbb R}g(r+w)g(r-w)\,dr$. The bracket is half the inner product of $g(\cdot+2w_i)+g(\cdot-2w_i)$ for $i=1,2$. This proves positivity of the kernel and the displayed Cauchy bound.

It therefore suffices to prove $J(U,U)\le Cu^2$ on each component. Conditioning on the independent flags then averages $J$ over the two labels. The upper bound averages to $Cuv$ because each individual mutual information is also a flag average and the labels are independent.

## The diagonal estimate

Set
$$
 f(d)=H(\sqrt{1-d}),\quad A(d)=2f'(d)=\frac{\operatorname{atanh}\sqrt{1-d}}{\sqrt{1-d}},\quad
 \Phi(d,p)=f(d)-f(d(1-p)).
$$
Use $A(1)=1$. For any $y$ in this region, $d=f^{-1}(z)$ and $1-q=f^{-1}(y)/d$. These are valid parameters because $0\le y\le z\le b$ and $z\ge t$. From the two blocks above with identical partners, writing $n=2-d$ and $T=(d/n)^2$ gives
$$
 u=\Phi(d,q),\qquad J=\tfrac n2\Phi(T,q^2)+\tfrac d2\Phi(1,q^2).
$$
Equivalently,
$$
 J=P(z)-\tfrac n2 f(T(1-q^2))-\tfrac d2 H(q),\qquad P(z)=2z-h(d/2).
$$
Here $h(d/2)$ is the entropy of the two block weights. At $y=0$ the subtractions vanish and $d/2=2p(1-p)$ for $h(p)=t$, so $J=P(t)=Ct^2$.

**Near the pure case, $0<y\le0.001$.** We have $0.065<d<0.068$ because $t\le z\le t+y$ and by the two endpoint values of $f$. Since $A$ decreases,
$$
 P'(z)=2-\frac{\ln((2-d)/d)}{A(d)}<0.45 .
$$
Put $r=1-q$. Then
$$
 y=h\left(\frac{dr}{2+2\sqrt{1-dr}}\right)\ge h(dr/4).
$$
Consequently $r<0.01$, and the denominator inside $h$ exceeds $3.999$. Using
$p(\ln(1/p)+1-p)\le h(p)\le p(\ln(1/p)+1)$, obtained by bounding $-(1-p)\ln(1-p)$ between $p(1-p)$ and $p$, gives
$$
 \frac{dH(q)}{2y}\ge
 \frac{3.999}{4}\frac{\ln(2/r)+0.995}{\ln(4/(0.065r))+1}>0.64.
$$
The last ratio is smallest at the upper endpoint for $r$. Therefore
$J\le P(t)+(0.45-0.64)y<C(t-y/4)^2\le Cu^2$, since $Ct/2<0.15$.

**Arm entropy at least $1/4$.** Here $z\ge t+3/16$ gives $d>0.27$. If $u=0$ then $q=0$ and $J=0$. Otherwise $u\ge dq A(d)/2$ by monotonicity of $A$. In each row use the bound $A(d)\ge m$ from the right endpoint. Thus $q\le q_0=2t/(a m)<1$.

| $d$ in $[a,b_0]$ | $m$ |
|---|---:|
| 0.27 to 0.4 | 1.33 |
| 0.4 to 0.5 | 1.24 |
| 0.5 to 1 | 1 |

Differentiation gives $-v A'(v)=(1-vA(v))/(2(1-v))\le1/2$ for $0<v<1$ since $A(v)\ge1$. Put $M=-\ln(1-q_0^2)/2$. Integrating yields $A(v(1-q^2))\le A(v)+M$ and
$$
 \Phi(v,q^2)\le v q^2(A(v)+M)/2 .
$$
Substitute into the two blocks and use $A(T)=n A(d)$ from the double-angle identity. The upper estimate on each of the three intervals is
$$
 \frac J{u^2}\le\frac1{A(d)}+\frac{1/d+M(1/n+1/d)}{A(d)^2}
 \le \frac1m+\frac{1/a+M(1/(2-b_0)+1/a)}{m^2}<3.51.
$$
The endpoint $d=1$ follows by continuity.

**Remaining region.** Write $\alpha=(t-u)/y$. The [certificate](check.py) subdivides $[0.001,0.25]\times[0,1/4]$ in $(y,\alpha)$ into 1,054 closed rectangles and proves $J<3.51u^2$ throughout. On $[l,r]\times[g,k]$ one has
$$
 t+(1-k)l\le z\le t+(1-g)r,\qquad u\ge t-kr .
$$
Use the two bounds on $z$ to bound $d=f^{-1}(z)$ between $d_0$ and $d_1$. With $e_0$ a lower bound on $f^{-1}(l)$, put $R=1-(1-e_0/d_1)^2$ and $T_i=(d_i/(2-d_i))^2$. Then $1-q^2\ge R$. By monotonicity of $f$,
$$
 2J\le(2-d_0)[f(T_1)-f(T_0 R)]+d_1[b-f(R)] .
$$
The test compares these bounds on the entire rectangle before accepting it.

Run `python3 -IBS check.py`. All bounds use integers and fractions. Square roots are bracketed by adjacent dyadics using integer square root. Logarithms are reduced to $[1,2]$, then bounded by summing the first 19 terms of twice the inverse hyperbolic tangent series with argument at most $1/3$. Each rounding and the entire tail cost at most $2^{-60}$ apiece. Inverting $f$ uses bisection on $h(p)$ and $d=4p(1-p)$. The certificate checks the constants in both analytic ranges as well.

The result concerns conditional quantum entropy on two specified independent preparations. It provides no inference of independence from repeated entrances, no claim that the entire accessible history reduces to a qubit, and no identification of the detector entropy with a gravitational entropy.
