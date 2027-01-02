# A sharp Walsh score through efficiency 0.69382928

**2a · [PC-005650](https://openrsi.foundation/openrsi-physics/commons/p/PC-005650/).** Keep the [four-mode Walsh experiment](WALSH_LOSS.md#what-alice-and-bob-compare). Alice sends a trusted equal mixture of two different labels in one of the two bases. Bob gets the program and reports a label or a timeout by his local deadline. Both the report rate $\eta$ and the outside-pair rate $L_{\rm out}$ count all attempts. For a memory of at most three quantum levels with unlimited classical records from the same encoder, the [score bound at six](WALSH_SIX.md) extends to **every $\kappa\ge23/4$**.

```math
 \eta-\tfrac32\kappa L_{\rm out}\le
 s=\frac{6-3\kappa+\sqrt{9\kappa^2-4\kappa+4}}8 .
```

At $\kappa=23/4$ this reads $\eta-(69/8)L_{\rm out}\le(\sqrt{4457}-45)/32\simeq0.680023966$. The [attaining device](WALSH_LOSS.md#a-memory-attaining-the-bound) gives the exact visibility threshold through $\eta_{23/4}\simeq0.693829285$, up from $\eta_6\simeq0.69264607$. The endpoint visibility is about $0.995386137$. The proof gives a sufficient range of sharp scores. A change of optimal device at $23/4$ has not been established.

**One distinguishing table.** Take isotropic noise with $\eta=0.69375$, $L_{\rm out}=0.00159$, individual error $w=3L_{\rm out}/2=0.002385$ and visibility $1-4w/(3\eta)$. Its score at $23/4$ is $0.68003625$, above the new ceiling. At six the score is $0.67944$, below $s_6$. The device attaining $s_6$ has $w_6<w$, so it stays above this table in score for every $\kappa\ge6$. The new separation is an exact probability statement. A finite trial would need independently certified accuracy resolving that margin. No device or photonic experiment is inferred from the repair law.

## The support test and its constants

Use the [same branch reduction](WALSH_LOSS.md#bound-for-each-classical-message). Alice samples the program and unordered pair independently and uniformly. Only the prepared system reaches the encoder. The decoder gets the program, the quantum memory and the classical branch. No entanglement or other input path bridges the cut. Erasures can depend on the input. In one branch let $z$ be a unit vector in the kernel of the trace-one reference marginal. Use the standard and real Walsh projectors $P_i,Q_j$. Write

```math
 Z=\sqrt{\kappa}\,z,\quad q_u=|\langle u,Z\rangle|^2,\quad
 p=\kappa-1,\quad d=2s,\quad t=d-1,\quad D=p+d=\kappa+t,\quad K=D(1-1/\kappa).
```

We seek positive operators $X,Y$ with sum $dI$ that dominate $\kappa P_i-pI,\kappa Q_j-pI$ respectively on $z^\perp$. The branch score is then at most $d/2$ by summing over the two decompositions of that marginal. Only labels with $q_u<1$ are active since the largest reward on $z^\perp$ is $1-q_u$. Each basis has at most three active labels. Let $P,Q$ be the sums of the active projectors, with ranks $n_P,n_Q$, and put

```math
 A_Q=\sum_{j\ {\rm active}}(1-q_j),\qquad
 \Phi_Q=\sum_{j\ {\rm active}}(1-q_j)\sqrt{q_j},
```

with the same notation on the P side. Use $q_i$ for a standard label and $q_j$ for a Walsh label when both occur.

For any positive definite operator $M$ and unit label $u$, the condition $M\ge\kappa uu^\dagger$ on $z^\perp$ is exactly

```math
 \kappa\left(\langle u,M^{-1}u\rangle-
 \frac{|\langle u,M^{-1}Z\rangle|^2}{\langle Z,M^{-1}Z\rangle}\right)\le1 .
 \tag{1}
```

Indeed the map $M^{1/2}$ sends the allowed test vectors onto the complement of $M^{-1/2}Z$. Project $M^{-1/2}u$ onto that complement and take its squared norm. We use the subtraction both to modify the two-pair construction and to constrain the errors in two tests that fail.

As in [the support calculation](WALSH_SIX.md#a-test-on-the-actual-three-dimensional-support), try $Y=\sum y_jQ_j$ with $y_j=(1-q_j)/(1-q_j/\kappa)$ for active labels and zero otherwise, and $X=dI-Y$. These are positive and $Y$ covers all Walsh rewards. For a unit vector in $z^\perp$ the probability of label $j$ cannot exceed $1-q_j/\kappa$, which gives this comparison directly. For $M=pI+X$ put

```math
 R=DM^{-1}=I+\sum r_j Q_j,\qquad
 r_j=\frac{y_j}{D-y_j}\le\frac{(1-q_j)_+}{K}.
```

For failure at a standard label $i$, (1) and the squared overlaps $1/4$ require

```math
 \frac14\sum r_j-\frac{|\langle i,RZ\rangle|^2}{\langle Z,RZ\rangle}>\frac t\kappa .
```

Here $\langle Z,RZ\rangle\le\kappa+3/(4K)$ by $q(1-q)\le1/4$, and $|\langle i,RZ\rangle|\ge(\sqrt{q_i}-\Phi_Q/(2K))_+$ by the triangle inequality. Thus a failure requires

```math
 A_Q>H+\alpha(\sqrt{q_i}-\beta\Phi_Q)_+^2,\qquad
 H=\frac{4tK}{\kappa}>1.26,\quad
 \alpha=\frac{4K/\kappa}{1+3/(4\kappa K)}>3.4,\quad
 \beta=\frac1{2K}<0.1 .
 \tag{2}
```

All decimals in the inequalities are exact rationals. To check the constants, put $y=1/\kappa\le4/23$. The positive root satisfies $\kappa(3t-1)=2t(1-t)$ and $1/3<t<0.365$, by evaluating at the endpoints. Hence $t\ge t_0=1/3+4y/27$. Use

```math
 H\ge4(t_0+yt_0^2)(1-y),\qquad K/\kappa\ge g=(1+y/3)(1-y).
```

The lower polynomial for $H$ decreases since the coefficients of $t_0+yt_0^2$ are positive and strictly decreasing in ascending degree. Also $g$ decreases. At $y=4/23$ the first bound exceeds $1.26$, $4g/(1+3y^2/(4g))>3.4$ and $y/(2g)<0.1$.

If either diagonal test succeeds we are done. Otherwise $A_P,A_Q>1.26$ and each active rank is two or three. A pair has active $q$-sum below $0.74$, a triple below $1.74$. With two pairs, orthogonal restrictions would give $P+Q\ge(1-1/\sqrt2)I$ by [the two-pair geometry](WALSH_LOSS.md#large-totals-in-both-bases), contradicting the combined sum below $1.48$. Parallel restrictions admit the original attaining dual. Its determinant identity is unchanged throughout this range.

## Three active standard labels and two active Walsh labels

Exchange bases if necessary. Adding and subtracting the two active Walsh columns gives signed sums on two disjoint coordinate pairs. Order and rephase the vectors so that in orthonormal coordinates $c,a,b,f$ the active standard labels are $(c\pm a)/\sqrt2,(b-f)/\sqrt2$, the omitted standard label is $(b+f)/\sqrt2$, and the Walsh pair is $(c\pm b)/\sqrt2$. Write $B=|Z_b|,\ C=|Z_c|,\ F=|Z_f|$. Then

```math
 B^2+C^2<0.74,\qquad
 \frac{|Z_b+Z_f|^2}{2}>\kappa-1.74>4,\qquad F>2\sqrt2-B .
```

Set $\ell=p+s$ and choose

```math
 X=\operatorname{diag}(s,d,\delta,d),\qquad Y=dI-X,\qquad
 \delta=\begin{cases}0&B\le0.8,\\0.15&B>0.8.\end{cases}
```

Both are positive. The first two standard labels are covered even on the full space since

```math
 \frac{\kappa}{2}\left(\frac1\ell+\frac1D\right)=1 .
```

This is the identity $2s^2+(3\kappa/2-3)s+1-\kappa=0$. The same identity covers both Walsh labels when $\delta=0$.

### Cost of the shift on the Walsh side

For $M=pI+Y$ the diagonal entries are $\ell,p,D-\delta,p$. For either Walsh label the full-space term in (1) exceeds one by $\kappa\delta/[2D(D-\delta)]$. After multiplying by $2(D-\delta)^2/\kappa$, the condition becomes

```math
 \delta\,\frac{D-\delta}{D}
 \le\frac{|(D-\delta) Z_c/\ell\ \pm Z_b|^2}
 {\langle Z,M^{-1}Z\rangle}.
```

For positive shift $C<0.317$, $D/\ell=1+s/(p+s)<1.13$, and $B>0.8$. The denominator is at most $\kappa/p$. Hence the right side is at least $(19/23)(0.8-1.13\cdot0.317)^2>0.16$.

### Gain on the third standard label

Now $M=pI+X$ has diagonal $\ell,D,p+\delta,D$. Write $U=D/(p+\delta)$. Apply (1) to $(b-f)/\sqrt2$ and multiply the excess of its full-space term over one by $2D$. This gives the exact test

```math
 \frac{\kappa(d-\delta)}{p+\delta}+2-2d
 \le \frac{|Z_f-U Z_b|^2}
 {1+\big((U-1)B^2+(D/\ell-1)C^2\big)/\kappa}.
```

The denominator on the right is $D\langle Z,M^{-1}Z\rangle/\kappa$. As $\delta<s$, it is bounded above by $1+0.74(U-1)/\kappa$. The numerator is bounded below by $[2.828-(1+U)B]^2$, with positive bracket in both rows below.

Use $U\le(4.75+1.365)/(4.75+\delta)$ and $\kappa\ge5.75$ on the right. The left side decreases with $d$ because $\kappa/(p+\delta)<2$, and decreases with $\kappa$ at fixed $d$ because $\delta<1$. Use $d=4/3,\ \kappa=5.75$ there.

| Shift $\delta$ | Upper bound for $B$ | Left side below | Right side above |
|---:|---:|---:|---:|
| 0 | 0.8 | 0.948 | 0.960 |
| 0.15 | 0.861 | 0.722 | 0.771 |

This proves both comparisons for complex kernels as well as real ones.

## Three active labels on each side

Choose a failed standard label $i$ and a failed Walsh label $j$. Both are active because the corresponding dual operators are positive. Write $u=3-A_P,\ v=3-A_Q$ for the two active $q$-sums and set

```math
 W=u+v,\qquad x=\sqrt{q_i+q_j},\qquad
 E=(\Phi_P^2+\Phi_Q^2)^{1/2}.
```

Adding (2) in both directions gives

```math
 W+3.4(x-0.1 E)_+^2<3.48. \tag{3}
```

Indeed the norm of the componentwise positive part of $(\sqrt{q_i},\sqrt{q_j})-\beta(\Phi_Q,\Phi_P)$ is at least $(x-\beta E)_+$ by the triangle inequality.

**The two unmarked labels matter.** Put $h_P=2-u+q_i$, and $h_Q=2-v+q_j$. Each is in $(0.26,2]$. By concavity of $(1-q)\sqrt q$ on $[0,1]$, the two labels other than the selected one contribute at most $h_P\sqrt{1-h_P/2}$ to $\Phi_P$, and likewise for Q. Also

```math
 (h_P-h_Q)^2\le h_P^3+h_Q^3 .
```

For the larger of the two numbers $h$, use $h-h^{3/2}\le4/27<0.26$ to bound the difference by $h^{3/2}$. Consequently the Euclidean norm of those two contributions is at most $(h_P+h_Q)/\sqrt2$. The selected labels contribute a vector of norm at most $x$. Thus

```math
 E\le x+(4-W+x^2)/\sqrt2 .
```

Since $4-W+x^2=h_P+h_Q>0$, (3) implies

```math
 W+3.4\left[0.9x-0.071(4-W+x^2)\right]_+^2<3.48. \tag{4}
```

**Weighted geometry.** The two estimates we need are

```math
 W\ge\kappa/2,\qquad W+\tfrac74 x^2\ge3.5 .
```

For the first, the two omitted projectors have sum of norm $3/2$. For the second use the [inverse calculation](WALSH_SIX.md#why-at-least-one-test-succeeds-or-the-parallel-construction-applies) with weight $\lambda=7/4$. Let $U$ have the two omitted vectors as columns and $V$ the two failed vectors. Set $\gamma=3.5/(23/4)=14/23$ and $c_0=2-\gamma$. Then $U^\dagger U,V^\dagger V\le(3/2)I$ and $U^\dagger VV^\dagger U=I/4$ by the Walsh overlaps. Hence

```math
 U^\dagger(c_0 I+\lambda VV^\dagger)^{-1}U
 =\frac1{c_0}U^\dagger
 \left[I-\lambda V(c_0 I+\lambda V^\dagger V)^{-1}V^\dagger\right]U
 \le\frac1{c_0}\left(\frac32-\frac{\lambda}{4(c_0+3\lambda/2)}\right)I<I .
```

Thus $P+Q+\lambda(P_i+Q_j)=2I-UU^\dagger+\lambda VV^\dagger\ge\gamma I$. Evaluating this quadratic form on $Z$ gives the second estimate since $\gamma\langle Z,Z\rangle=\gamma\kappa\ge3.5$.

**Contradiction in three ranges.** The left side of (4) is nondecreasing in $W$. Substituting $3.5-1.75x^2$ gives the bracket before its positive part as $b(x)=0.9x-0.071(0.5+2.75x^2)$.

* For $0\le x\le0.5$, use $x^2\le0.5x$ to get $b(x)\ge0.8x-0.036$. Therefore the left side is at least $3.5-1.75x^2+3.4(0.8x-0.036)_+^2$. This exceeds $3.4818$ both before $x=0.036/0.8$ and at the minimum of the subsequent quadratic.
* For $0.5\le x\le0.6$, the concave quadratic $b(x)-0.72x$ is positive at both endpoints. Since $3.4\cdot0.72^2>1.75$, the left side exceeds $3.5$.
* For $x\ge0.6$, return to (3). Each $(1-q)\sqrt q\le2/(3\sqrt3)$, so $E\le\sqrt{8/3}<1.64$. The left side of (3) is at least $2.875+3.4(0.6-0.164)^2>3.52$.

This excludes simultaneous failure in the remaining case. The resulting bound is per encoder branch and survives arbitrary classical mixing.

## Attainment and checks

The [parallel device and its average over 96 transformations](WALSH_LOSS.md#a-memory-attaining-the-bound) require only the positive root and the branch identity used above. In its parameter $r$ the endpoint is $r_{\ast}=(69-\sqrt{4457})/38$, the smaller root of $19r^2-69r+4=0$. For $0<r\le r_{\ast}$ put

```math
 \kappa=\frac{1-r^2}{3r-r^2},\qquad
 \eta=\frac{2(1+r^2)}{3(1+r^2)-2r},\qquad
 w=\frac{2r^2}{3(1+r^2)-2r}.
```

Then $\eta-\kappa w=s$. In the isotropic family with $w=3\eta(1-v)/4$, this witnesses the threshold $v=1-4r^2/[3(1+r^2)]$ at that efficiency. As $r$ increases, $\kappa$ decreases and $\eta$ increases. The score excludes higher visibility, and uniform random replacement of some labels gives all lower visibilities in $[0,1]$. The limiting device and thinning still cover every efficiency through $2/3$.

Run `python3 -IBS walsh_further.py` here for the [rational checks](walsh_further.py). These cover the scalar bounds, all 24 choices of a missing standard coordinate and a Walsh pair, both shifted tests, all 144 weighted triple comparisons by positive pivots, the three final ranges, the endpoint brackets and the separating probability table. The rational example $r=1/17$ has $\kappa=5.76$ inside the additional range. Run `python3 -IBS walsh_loss.py` to check all effects of this device. It reports on $145/209$ of attempts with an outside report on $1/627$ of attempts.
