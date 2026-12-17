# What selects the envelope

**2b · Conditional uniqueness.** Use the unit background $g$, $A,F,q,D$ and the smooth branch through $O$ in [the envelope construction](ENVELOPE.md#the-observer-comparison). Work on a connected open neighbourhood of $O$ with $D>0$, $\cos\lambda>0$. Fix the matched events and the calibration of $\tilde g=a^2g/P^2$, with $P>0$ of class $C^3$. Write $k=q^\sharp$ and let $W$ be the constant spatial covector $(-4/5,3/5,0,0)$ with zero time component.

Suppose observers comparing local ruler ratios $P$ find the following.

1. Along each phase leaf, the background parallel change of the gradient is isotropic. At a given event one number $\kappa$ works for every displacement $V$ with $q(V)=0$,
   $$
   \nabla_V\operatorname{grad}_g P=\kappa V .
   $$
   This compares the **full** gradient vectors, including the component transverse to the leaf.
2. The ratio is constant along its null generators, $k(P)=0$.
3. At the centre the scale passes $P(O)^2=1+|dP|_g^2(O)$.

Then exactly the following family is possible, with constant parameters,
$$
 P=C-\alpha F+\beta WX,\qquad C=\sqrt{1+\alpha^2+\beta^2}.
$$
The transverse slopes at $O$ read $-\alpha$ along $Z$ and $\beta$ along $W$. A zero $W$ slope, or local reflection symmetry across $WX=0$, selects the [one-parameter solution](ENVELOPE.md#the-exact-implication). Within this family a nonzero $Z$ slope distinguishes radiation from vacuum. These conditions test gradient transport and one absolute normalization. They require independent scale comparisons across an open region. The central angular records and the [displaced clock comparisons](ENVELOPE.md) alone do not establish them.

## Proof

Use the ambient metric to raise and lower indices. The null covector $A'$ is nonzero and $A'X=0$, so $k=(A')^\sharp$ is tangent and $d\lambda=-q/D$ never vanishes. By symmetry, condition 1 gives
$\nabla^2P=\kappa g+f q\otimes q$ for some scalar $f$. For the ambient vector $J=\operatorname{grad}_gP+PX$, differentiation on the hyperboloid gives
$$
 dJ=(\kappa+P)dX+ f (A')^\sharp q .
$$
Apply the exterior derivative componentwise. The term in $A''^\sharp$ vanishes since $d\lambda\wedge q=0$. Thus $d(\kappa+P)\wedge dX$ takes values in the line spanned by $(A')^\sharp$. Modulo that line $dX$ has rank three. A nonzero $d(\kappa+P)$ would force rank at most one, so $\kappa+P=C$ is constant.

Define the ambient covector $L=(J-CX)^\flat$. Then $LX=P-C$ and $dL=-Df A'\,d\lambda$. Here $Df$ denotes the product $D\,f$. Locally $L$ depends only on $\lambda$, with $L'=-Df A'$. Condition 2 says $L\cdot A'=0$. Differentiating twice gives $L\cdot A''=L\cdot A'''=0$ since $(A')^2=A'\cdot A''=0$.

For this curve $A''=2\tan\lambda\, A'+(0,\sec\lambda\,(Z+S-b))$, hence $(A'')^2=\sec^2\lambda$ and $A'\cdot A'''=-\sec^2\lambda$. The Gram determinant of $A',A'',A'''$ is $-\sec^6\lambda$. The orthogonal complement has basis $A,W$ by differentiation of $A^2=1$ and $(A')^2=0$ and the fixed spatial plane of $b$. Write $L=-\alpha A+\beta W$. Since $L'$ is parallel to $A'$, both coefficients are locally constant and therefore constant on the connected patch. Also $Df=\alpha$. At $O$, $F=WX=0$, $dF=Z\,dX$, so condition 3 fixes the positive $C$. Conversely the displayed family passes all three tests by the Hessians of $F$ and $WX$.

## Equivalent curvature classification for nonzero radiation

By the [conformal identity](ENVELOPE.md#the-exact-implication), the family gives
$$
 G(\tilde g)+3\tilde g/a^2=\frac{2\alpha}{PD}\,q\otimes q .
$$
Conversely assume the left side is $\rho q\otimes q$ everywhere on this branch, with $\rho$ nonzero **at least somewhere**. The trace-free part gives condition 1 with $f=P\rho/2$. The trace gives
$$
 1+|dP|_g^2-P^2-2\kappa P=0,
 \quad\text{equivalently}\quad L^2=C^2-1 .
$$
Hence $0=d(L^2)=-2Df(L\cdot A')d\lambda$. Wherever $f\ne0$ this proves condition 2. The local argument above makes $Df$ a nonzero constant on each such connected component. Each component is closed in the patch by continuity and $D>0$, so one nonempty component covers the patch. The trace fixes the same positive $C=P(O)$ and $\rho>0$ precisely for $\alpha>0$. In the identically vacuum case $L$ can instead be any constant ambient covector with $L^2=C^2-1$ and $C+LX>0$. The curvature argument then cannot infer generator stationarity.

The classification fixes the phase leaves and the conformal chart. Selecting those leaves from actual shared signals and measuring the ruler response remain separate premises.
