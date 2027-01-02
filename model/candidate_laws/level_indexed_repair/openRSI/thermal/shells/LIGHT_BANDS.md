# Can two light surveys predict a free release?

**2b · OW-26 and OW-27 · conditional theorem.** Yes, for a signed angular mean in the weak static comparison below. One observer at R sends a grazing ray to a marked ring at $2R$. A second observer there repeats the test out to $4R$. If **the second excess sweep is half the first**, the two optical signs force an inverse-square contribution to the mean release acceleration throughout both intervals. Its coefficient follows from the first sweep. One uniform term remains. Two releases can test the prediction without measuring that term.

This gives a test without the independently measured outer shape or the displaced volume survey. It determines a length parameter from light. OW-26 still needs an independent inertial source and a derivation of the strength. For OW-27 reserve other rays and clock readings. None of these optical readings has been identified on the signed payment records.

[Conventions and the area test](MEAN_FIELD.md) · [Synthetic checks](light_bands.py)

## A prediction for three rings

Use the same static first variations, physical area registration, matched preparations, local clock standards and signed rotation averages as in [the survey](MEAN_FIELD.md#what-observers-would-compare). Let A, B and C be the observers at the three rings. They agree on the endpoints and directions of contiguous direct ray branches. The radii are areal radii, in common comparison units. Measure the change of the outward sweep at fixed local launch angle, with changes of apparatus position included. Require a differentiable outward path, including the one-sided limit for a tangential launch. For oblique rays measure a radial return separately with turnaround accounted for.

Write $C_p(R)$ for the change of sweep from R to $2R$ with sine of launch angle $0<p\le1$. Let E be the change of the radial echo time measured at A, with local light speed one. Define

$$
 u=\sqrt{1-p^2},\quad v=\sqrt{4-p^2},\quad
 q=\frac{3p}{22}(u-u^2/v),\quad
 c_p=\frac{(4-3p^2/2)/v-2u}{p}-q(4\ln2-2).
$$

The length inferred from light is $m_p(R)=(R C_p(R)-q E)/c_p$. At tangency $q=0$ and $c_1=5/(2\sqrt3)$. No echo enters. For $p=1/\sqrt2$ this is the earlier joint reading.

Assume $U,V\ge0$ throughout the comparison. These are independent restrictions on the change of the two optical traces. Then for any two launch choices p and l,

$$
 \frac{k(R)}3 \le m_p(R) \le \frac{k(2R)}3
 \le m_l(2R) \le \frac{k(4R)}3 .
$$

Equality of the two inferred lengths at value M forces $k=3M$ and $U=V=0$ from R to $4R$. In particular, with $a(r)$ the inward slope measured by the releasing observer,

$$
 a(r)=M/r^2-\lambda r,\qquad
 \frac{r^2}{7}[8a(r)-4a(2r)]=M\quad(R\le r\le2R).
$$

Every other launch gives that same length on any contained doubled interval. To predict the clock transfer, a separate bearing or the full acceleration, measure one spatial turn to get $\lambda$ as in [the area argument](MEAN_FIELD.md#what-one-comparison-forces). For example the change of log rate from A to B must be $M/(2R)-3\lambda R^2/2$. Two grazing sweeps leave both this transfer and the radial echo unused.

## Proof for every outward angle

Put $s=r/R$, $K(s)=k(Rs)$, $D(s)=R U(Rs)$ and $H(s)=R V(Rs)$. Thus $K'=D+H$. Write $F(s)=R f_1(Rs)$ and $N(s)=R[n(Rs)-n(R)]$. The first-order relations give $N'=K/s^2+F/s$ and $(F/s^2)'=2(K-sD)/s^4$.

Define

$$
 S=\frac{p}{\sqrt{s^2-p^2}},\quad
 A=S-p/v+2q(2-s),\quad B=-S/(2s)+q,\quad
 G(s)=\int_1^s x[A(x)+xB(x)]\,dx .
$$

In the [ray and echo integrals](MEAN_FIELD.md#two-reserved-light-readings-with-no-fitted-uniform-term) replace the impact length by $pR$. Integration by parts on the N term gives $J=R C_p-qE=\int_1^2(A N'+B F)\,ds$. At tangency the singularity is integrable and $SN\to0$ at launch. Direct integration gives

$$
 G=\frac p2(\sqrt{s^2-p^2}-u)-\frac p{2v}(s^2-1)
       +q[2(s^2-1)-(s^3-1)/3].
$$

Both endpoint values vanish, which cancels the uniform term. Substitute for $N'$ and integrate $G'F/s^2$ by parts to obtain

$$
 J=\int_1^2(\alpha K+\beta D)\,ds,\qquad
 \alpha=(s^2A-2G)/s^4,\qquad\beta=2G/s^3 .
$$

* $G'/s=S/2-p/v+q(4-s)$ strictly decreases, so G is positive inside.
* $(s^2 A-2G)'=-p^3s/(s^2-p^2)^{3/2}-4qs^2<0$ and the numerator is zero at 2. Thus $\alpha>0$ inside. Substitution of $F=-2/s$, $N=1-1/s$ in the two ray integrals gives $c_p=3\int_1^2\alpha\,ds>0$.
* $s^4(\alpha-\beta')=4G+s^2(p/v-4q)>0$ since $4qv/p=6u(v-u)/11\le6/11$. Hence $0<\beta(s)<\int_1^s\alpha$ in the interior.

The lower estimate follows from increasing K and $D\ge0$. For the upper estimate define $I(s)=\int_1^s\alpha$. Then

$$
 \frac{c_p}3 K(2)-J
 =\int_1^2 [(I-\beta)D+I H]\,ds .
$$

The coefficients are strictly positive inside. Either endpoint equality forces D and H to vanish throughout by continuity. Apply this twice on consecutive intervals. The release law follows by integrating the two first-order relations with constant k.

## What finite precision buys

If the registered interval for the second length lies strictly below the first, the hypotheses fail. If they overlap, bound the difference by the upper second value minus the lower first value. For $1<x<2$ the first band obeys

$$
 0\le k(2R)-k(Rx)
 \le \frac{c_p[m_l(2R)-m_p(R)]}{I(x)-\beta(x)} .
$$

Indeed $I-\beta$ increases. On the second band, with $\alpha_l$ for its own launch angle,

$$
 0\le k(2Rx)-k(2R)
 \le \frac{c_l[m_l(2R)-m_p(R)]}{\int_x^2\alpha_l(s)\,ds}.
$$

These bounds deteriorate at the far ends. They need actual error bounds including angular sampling, matching standards between preparations and the finite perturbation.

With the [area comparison](MEAN_FIELD.md) and the signs from the inner rim through $2R$ one has $3M_A\le k(R)$. A **single** light measurement with $m_p(R)=M_A$ now replaces the outer shape equality. It forces the release branch from the inner rim to $2R$. For $1\le x<2$,

$$
 0\le k(Rx)-3M_A\le
 \frac{c_p(m_p(R)-M_A)}{\int_x^2\alpha(s)\,ds}.
$$

For this last lower test and its equality case alone one can weaken the signs to $U\ge0$ and $k'\ge\rho U$ for a fixed $\rho>0$ through the whole domain. This keeps the lower integral nonnegative and makes constant k imply $U=V=0$. The upper tests above use the stronger signs.

## A control even with every angle

Take a smooth function $\phi$ supported strictly between two rings. Multiply the flat comparison metric by $1+2\epsilon\phi$. Light paths and angles are conformally invariant and the endpoint clocks, areas and the area survey below the band stay fixed. In areal coordinates $n=\phi$, $f_1=2r\phi'$, $k=-r^2\phi'$, $U=-r^2\phi''$ and $V=-2r\phi'$. Every ray and endpoint echo in the test agrees while an intermediate release has $a=\phi'$. The sign conditions exclude this account. It illustrates why even perfect endpoint timing and bearing measurements alone cannot force the release reading.
