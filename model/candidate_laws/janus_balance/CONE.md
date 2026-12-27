# Can one fixed comparison select a round cone?

**Yes in response space, subject to a testable invariance assumption.** One fixed boost and the sixty proper turns suffice on the interval below. No continuously variable boost setting is required. The [fresh experiment](FRESH.md) puts both numerical inputs inside this interval. It also shows why the proposed interpretation fails for an ordinary retained port.

[Exact calculation and interval certificate](cone.py) · [Checks in two representations](test_fresh.py) · [Paper theorem](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L736-L752) · [Lorentz module](../../../Lean/Geometry/CanonicalLorentzModule.lean#L1-L37)

Experimental Janus Balance. Janus is the reference candidate and the final law is unknown. This is a finite mathematical implication relevant to OPH-10. It does not identify a physical displacement.

## 2a · What the two signs would do

Use the three-dimensional span of the [six contrasts](RETURN.md) with its stated inner product. Write $M$ for the response to the directed comparison, $d=M\cdot M$ and $u$ for the unit direction of port 5. The proposed use of two successive positive signs sends a unit question $v$ to $w/t$ where

$$
(t,w)= B_M(1,v),\qquad
B_M(a,v)=\left(\frac{(1+d)a+2M\cdot v}{1-d},
 v+\frac{2(a+M\cdot v)}{1-d}M\right).
$$

This follows by applying $F_+$ twice and using $TM=M$, $T^2=(1-d)I+MM^*$. The two-negative operation gives the inverse. The components perpendicular to $M$ are fixed. In the remaining plane the matrix has diagonal $(1+d)/(1-d)$ and off-diagonal $2\sqrt d/(1-d)$. Thus it is a boost of rapidity $2\operatorname{atanh}\sqrt d$. The time-like coordinate here is an intensity used to normalize the other three coordinates. Each unnormalized two-sign branch uses an extra factor $(1-d)/4$ on a unit input. Multiplying by a positive constant makes no difference to cone preservation.

**Claim.** Let $C$ be a nonzero closed convex pointed cone in this real four-dimensional space. Suppose the sixty proper port turns and $B_M$ all map $C$ onto itself. If

$$
.39\le d\le .45,\qquad .57\le |M\cdot u|\le .624 ,
$$

then $C$ is exactly one of $a\ge |v|$ and $a\le-|v|$. The claim holds over this whole box, including values unrelated to the exact pole weights.

## 1 · Getting small transformations from the two fixed turns

Take the one-place or two-place turn $R$ about $u$, and put $N=RM$. Both $B_M$ and $B_N$ preserve the cone. The two directions span a plane since $(M\cdot u)^2<d$. Work just in that plane and the intensity coordinate. To check the matrices directly use

$$
H(x,y)=\begin{pmatrix}x&y\\y&-x\end{pmatrix},\qquad
A=\frac{I+H(M)}{\sqrt{1-d}},\qquad D=\frac{I+H(N)}{\sqrt{1-d}} .
$$

Here $M,N$ are expressed in an orthonormal basis of their plane. Sending $X=aI+H(v)$ to $AXA^\top$ gives $B_M$ on this three-space, and similarly for $D$. Both matrices have determinant one. The orthogonal spatial direction outside the plane is fixed throughout.

Let $L=ADA^{-1}D^{-1}$. Direct multiplication, using $H(M)^2=dI$, gives

$$
t=\tfrac12\operatorname{tr}L
 =1-\frac{2(d^2-(M\cdot N)^2)}{(1-d)^2},\qquad
 -41/121\le t<1.
$$

Put $\theta=\arccos t$. The two eigenvalues are $e^{\pm i\theta}$. In a conjugate pair of eigenvectors, real matrices of determinant one have entries $\begin{pmatrix}a&b\\\bar b&\bar a\end{pmatrix}$ with $|a|^2-|b|^2=1$. For $A$ in this basis, $\Re a=1/\sqrt{1-d}$. Cayley–Hamilton gives $\operatorname{tr}(LA)=(2t-1)\operatorname{tr}A$ by moving the last $A$ to the front of the trace. Thus $|\Im a|=|\Re a|(1-t)/\sin\theta$ and

$$
|a|^2=\frac{2}{(1-d)(1+t)} .
$$

Suppose some integer $n$ gives

$$
0<\kappa^2=\frac{8\sin^2(n\theta)}{(1-d)(1+t)}<1 .
$$

Write $K=L^n$ and form $A_0=A$, $A_{j+1}=A_jKA_j^{-1}$. The upper right entry satisfies
$|b_{j+1}|=2|\sin(n\theta)|\,|b_j|\sqrt{1+|b_j|^2}$.
It starts nonzero, stays nonzero and decreases by a factor at most $\kappa$ at each step. The diagonal of $A_{j+1}-K$ is of order $|b_j|^2$. Therefore $A_{j+1}K^{-1}$ tends to the identity through distinct elements, with an off-diagonal first-order change.

For completeness, divide the difference from the identity by $|b_{j+1}|$ and take a converging subsequence. Its limit $X$ has upper right entry of modulus one, conjugate lower left and zero diagonal. Powers with exponents approaching $s/|b_{j+1}|$ to within one converge to $\exp(sX)$ for every real $s$, using inverses for negative powers. These transformations preserve $C$ by continuity and closedness. Conjugation by $K$ rotates the upper right entry by $2n\theta$, giving a second independent generator since $0<|\sin(n\theta)|<1/2$. Their matrix commutator gives the imaginary traceless diagonal direction. Indeed the group commutator at parameter $h$ is $I+h^2[X,Y]+O(h^3)$, so the same powers argument applies. The three generators span the real traceless matrices in this basis. Products with parameters divided by $m$, raised to power $m$ and sent to the limit, supply the exponentials of all linear combinations.

In particular the cone admits **every** boost in the original plane. Conjugating one direction by the proper turns gives a spanning set of spatial directions, since no line is invariant under the fivefold turns around two different axes, and an invariant plane would give such a line. The boost generator is linear in its direction, so the same product limit gives every boost. Averaging the turns gives $(a,0)$ from every $(a,v)$ in $C$. A nonzero spacelike vector could be boosted to a vector with zero intensity, so the sum of its other 59 rotated copies would supply its negative. Pointedness excludes this. The central ray, all its boosts and their limits fill a whole time cone. Both orientations cannot occur.

## 2a · Checking the contraction without assuming exact measurements

At the exact directed means, $d=(3-2/\sqrt5)/5$ and $M\cdot u=3/5$. For the two-place turn the half trace is $(-27+13\sqrt5)/4$. The [exact check](test_fresh.py) gives $0<\kappa^2<1/25$ at $n=3$. The following check works without fixing either reading to that value.

If $\theta/\pi$ is irrational, comparing the fractional parts of the first $m+1$ multiples in $m$ equal bins gives arbitrarily small nonzero sines. If it is a reduced fraction $j/q$, the smallest nonzero absolute sine is $\sin(\pi/q)$. All $q\ge15$ give contraction since $8(\pi/15)^2 < (1-.45)(1-41/121)$. This leaves 63 reduced fractions. Removing those outside the half trace bound or already guaranteeing contraction leaves 18.

Could both turns be exceptional? Write $a=1-\cos(2\pi/5)$, $b=1-\cos(4\pi/5)$, $X=d/(1-d)$ and $Y=(d-(M\cdot u)^2)/(1-d)>0$. For a candidate pair of half traces $t_1,t_2$ put $U=(1-t_1)/(2a)$ and $V=(1-t_2)/(2b)$. The turn formula for $M\cdot N$ gives

$$
U=2XY-aY^2,\quad V=2XY-bY^2,\quad
Y^2=(U-V)/(b-a),\quad X=(U+aY^2)/(2Y).
$$

The [certificate](cone.py) uses 160-bit ball arithmetic. It excludes 303 of 324 pairs by the $Y^2$ bounds. For the other 21 either $X/(1+X)$ or $(X-Y)/(1+X)$ lies strictly outside its allowed interval. Any unresolved comparison at the final exclusion would stop the calculation. Thus at least one of the two commutators supplies the required powers.

## 2b · The missing identification

The argument is about a proposed transformation on **comparisons**. The box concerns its two parameters. It does not bound errors in the action of an approximate boost, and the proof uses arbitrarily many exact compositions. A finite sphere can test individual words. A physical application requires an action on independently matched signals, angles and clock readings that preserves the actual order cone in both directions. The three-direction control already prevents an identification based solely on the ordinary signed reset. Nothing here calibrates proper time, motion or gravity.

~~~sh
python -B -m model.candidate_laws.janus_balance.cone
~~~
