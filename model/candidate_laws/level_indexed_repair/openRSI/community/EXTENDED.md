# The exact cost of adding inner directions

**2a · [Physics Commons PC-91359](https://openrsi.foundation/openrsi-physics/commons/p/PC-091359/) · [Exact replay](planes_extended.py)**

Take the sign correlations $C\cos u\cos v+S\sin u\sin v$, $C=\sqrt{1-S^2}$ and $0<S\le1/8$. Alice and Bob compare one chosen sign each per trial. A local model means a distribution of sign strings sampled before either choice. The following cost concerns that distribution. Its bound uses only products the observers can compare.

Bob takes $0,\pm\beta,\pi/2$. Alice takes $0,\pm\alpha,\pm\beta$ and **any further finite list of paired directions** $\pm u$ with $0\le u\le\pi/2$. Define

$$
p=(1-C)/2,\quad B=1-S,\quad K=C+2B,\quad R=\sqrt{K^2+S^2},
$$
$$
\cos\beta=B/C,\qquad V=S\sin\beta=S\sqrt{2S/(1+S)},\qquad
\tan\alpha=S/K,
$$
$$
H=\max_{u\text{ on Alice's list}} ((C-B)\cos u+V\sin u),\qquad
\delta=S+2p-H .
$$

Take angles in the first quadrant in these definitions, and let $\gamma$ attain the maximum. Write $X=A_0$, $Q=B_{\pi/2}$.

**Theorem.** The smallest possible probability of

$$
B_0=X,\qquad B_{\pm\beta}=-X
$$

is exactly

$$
r=\frac{R-K}{2}-\frac34\delta
\ \ge\ p\frac{1-8S}{3(1+S)} .
$$

The same minimum holds if the event also requires $A_{\pm\gamma}=X$ and $A_{-XQ\alpha}=-X$. This forces Alice to switch away from her axis sign and return. Indeed $\gamma>\alpha$ as checked below. Its unrestricted maximizer is $\gamma_* = \arctan(V/(C-B))$.

On the initial five-by-four menu $\delta=4pS/(1+S)$. Adding $\pm\gamma_*$ strictly increases the minimum and saturates it even for every further paired Alice list. In every case $r/p\to1/3$ as $S\downarrow0$.

Existence for four Bob settings is already known from [issue 14906](https://github.com/OpenRSI-Foundation/physics-commons/issues/14906). The bound constrains how often any model must assign both outer signs opposite to the axis sign when the two axis signs agree. That joint assignment concerns alternative settings and cannot itself be read on a single trial. For $S\le1/16$, $\tan(\beta/2)=\sqrt{S/(1+C)}\ge11S/4$, whereas $\tan(\alpha/2)=S/(R+K)<11S/4$. On trials with agreeing axes, the [many-scale construction](SCALES.md) gives $X\mathbb E[B_{+\beta}+B_{-\beta}\mid\text{shared variables}]\ge0$. This follows from equal activation probabilities at the two orientations and opposite signed means when active. Conditional on the shared variables, Bob can couple his two private draws to make the two $-X$ events disjoint. This preserves each conditional marginal and every product comparison with Alice, including added Alice choices using the same shared data and independent private randomness. It would give zero probability to the required reversal. Thus an extension must abandon this conditional-mean property or let Alice use additional common data. Changing only the weak-channel sign correlations, the auxiliary endpoint or the branch with disagreeing axes cannot suffice while this property holds. The full disk question remains open.

With two pairs on Bob's list the two separate minima can be [incompatible](COUPLING.md). The [six-setting theorem](SIX.md) finds their sharp joint replacement on a continuous family.

## A certificate from sign comparisons

Write $J=A_0 B_0$ and introduce half-sums and half-differences by

$$
A_{\pm\alpha}=B_0a\pm g,\quad
A_{\pm\gamma}=B_0c\pm k,\quad
B_{\pm\beta}=A_0b\pm h.
$$

Each pair $(a,g),(c,k),(b,h)$ belongs to $\{(\pm1,0),(0,\pm1)\}$. For the event $E$ including both extra requirements,

$$
4\mathbf1_E\ge -6+J+2a+3c-b+4Jab-3Jcb+3kh+2gQ .
$$

For $b=0$ use $a+gQ\le1$ and $c+kh\le1$. For $b=J$ use $3a+gQ\le3$. For $b=-J$ the right side is $-6+2J-2a+6c+2gQ$, nonpositive unless $J=c=1$. In that case it equals $2(1-a+gQ)=4\mathbf1_E$. Taking expectations gives

$$
4\Pr(E)\ge -6+C-B+2R+3H=4r.
$$

To check the parameters, $H$ lies between its value at $\beta$ and $H_*=\sqrt{(C-B)^2+V^2}$. The former is $S+2p-4pS/(1+S)$. The latter is strictly smaller than $S+2p$ since $(S+2p)^2-H_*^2=8pS-V^2>0$. The derivative at $\beta$ is $\sin\beta\,(B-C+SB/C)$, strictly negative since $B(C+S)-C^2=B(C-1)<0$. The value at $\beta$ is greater than $S$. At $0\le u\le\alpha$ the value is at most $S-2p+S^2/K<S$ since $K>8/3$. Thus $\gamma>\alpha$, and adding the unrestricted maximizer strictly improves the initial bound. Finally $R\le3$, $K\le3C$ give $(R-K)/2=S^2/[2(R+K)]\ge p/3$, proving the claimed estimate.

## A common distribution for Bob

Use $A_0=1$, $B_0=J$ for now. Set

$$
t=p-\delta/4+r,\qquad w=H-2t,\qquad m=1-H+t .
$$

These are the masses for $Jb=-1,0,1$ respectively. The complete choice is

| $J$ | $b$ | Mass |
|---|---|---|
| −1 | −1 | $\delta/4$ |
| −1 | 1 | $p-\delta/4$ |
| 1 | −1 | $r$ |
| 1 | 0 | $w$ |
| 1 | 1 | $m-\delta/4$ |

Use a fair sign $Q$ and, where $b=0$, an independent fair sign $h$. Elsewhere $h=0$. Thus $\mathbb E J=C$, $\mathbb E b=B$ and the outer reversal costs exactly $r$.

Here are bounds used in completing the distribution. Since $C>0.99$,
$t\le p+S^2/(4K)<0.35 S^2$.
Also $2t=R-3+2H$ and $w=S+\delta-(R-K)$, so

$$
2V\le w\le S.
$$

Indeed $R-K\le S^2/(2K)$ and $2V/S\le 2\sqrt{2/9}<0.95$, while $\delta\le4pS/(1+S)\le 2p/3\le R-K$. These imply the five masses are nonnegative. For the reversal mass, the estimate for $r$ is strict at $1/8$ since $R<3$.

## Completing Alice's entire menu

Fix any Alice parameter $u$ in the first quadrant and write $x=\cos u$, $y=\sin u$, $U=Sy$, $T=Vy$. For $A_{\pm u}=B_0a\pm g$ we need

$$
\mathbb E a=Cx,\quad \mathbb E[Jab]=Bx,\quad
\mathbb E[gQ]=U,\quad \mathbb E[gh]=T .
$$

Within each Bob class one can assign mean pair $(a,gQ)$ anywhere in $|a|+|gQ|\le1$ by mixing the four allowed vertices. We specify contributions **including** class mass.

Take
$$
e=\min\{t,m-Bx,(C-B)x/2\}.
$$
On the three classes $Jb=+1,-1,0$ use contributions to $\mathbb E a$ of
$$
A_+=Bx+e,\qquad A_-=e,\qquad A_z=(C-B)x-2e.
$$

These sum to $Cx$ and the signed difference gives $Bx$. We have $0\le A_+\le m$, $|e|\le t$ since $m+t=1-w\ge B$, and $A_z\ge0$. In addition $A_z+T\le w$.

* If $e=t$ the last inequality is $(C-B)x+Vy\le H$, the menu condition.
* If $e=m-Bx$ it becomes $(C+B)x+Vy\le 2-H$. Indeed
  $\sqrt{(C+B)^2+V^2}+H_*\le2$.
  To see this, write $l=\cos(\beta/2)$ and $n=\sin(\beta/2)$. The sum is $2l\sqrt{C^2l^2+S^2n^2}+2n\sqrt{C^2n^2+S^2l^2}\le2$ by Cauchy–Schwarz.
* Otherwise $A_z=0$ and $T\le w/2$.

The remaining capacity on the first two classes is $L=m+t-A_+-|e|$. On the zero class we can give $gQ$ any contribution $G$ with
$$
T\le G\le w-\max(A_z,T).
$$
Indeed split the zero class into the two equal halves $hQ=\pm1$. Assign $gQ$ contributions $(G\pm T)/2$ there, each between zero and $w/2$. This gives $\mathbb E[gh]=T$. The leftover capacities sum to $w-G\ge A_z$, so distribute $A_z$ between them.

It remains to check $U\le L+w-\max(A_z,T)$. This permits $G=\max(T,U-L)$ and leaves $U-G\in[0,L]$ for the two nonzero classes.

* For the bound with $A_z$, if $e\ge0$ use $Cx+Sy\le1$. If $e<0$, then $e=m-Bx$ and the needed $U\le1-Cx+2e$ follows from $Kx+Sy\le R=1+2m$.
* For the bound with $T$ it suffices that $Bx+(S+V)y\le1-2t$. By Cauchy–Schwarz the left side is at most $\sqrt{(1-S)^2+(3S/2)^2}$. Squaring and using $0<S\le1/8$ bounds this by $1-0.7S^2\le1-2t$.

For each listed angle sample these responses conditional on the same pre-sampled Bob data, using the class contributions divided by class masses. At $u=0$ keep the original $A_0=1$, whose comparisons already hold. Finally flip $g$ at all angles and $h,Q$ together with probability one half, then independently flip both complete strings with probability one half. The first flip cancels mixed terms and the second gives fair signs. The required products follow, proving attainment.

Run `python3 -IBS planes_extended.py` for an exact replay.
