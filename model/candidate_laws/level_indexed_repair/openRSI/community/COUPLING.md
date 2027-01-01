# Two angle pairs force more reversals than either separate optimum allows

**2a · Partial theorem for [Physics Commons PC-91359](https://openrsi.foundation/openrsi-physics/commons/p/PC-091359/) · [Exact replay](planes_coupling.py)**

Alice and Bob compare one sign each per matched trial with prescribed product means $C\cos u\cos v+S\sin u\sin v$, $C=\sqrt{1-S^2}$, $0<S\le1/8$. A local model draws two sign strings independently of the settings. When the strong-axis answers agree, a **reversal** at Bob's pair $\pm\beta$ means both answers are opposite that common sign. This is a statistic of the proposed sign strings, inferred here from constraints on observable products.

[The single-pair theorem](EXTENDED.md) gives an exact minimum for a particular four-setting Bob list. Three results here address what happens when those lists must share one model.

* One hidden probability gives a joint inequality for any number of pairs. It eliminates to a median term involving only the chosen directions.
* For every $0<S\le1/8$, there are two pairs that admit a common local model but force the larger of their reversal probabilities strictly above the maximum of the single-pair bound below. Each pair in isolation attains its own lower bound against the same Alice list.
* On a rational seven-by-six menu the inequality gives the exact joint minimum of the **sum**. Its excess over the sum of separate minima is $14413/3942282500$.

This prevents assembling the listed settings from separately optimal four-setting models. The rational example itself is Bell-local. The unrestricted disk remains open.

## One probability shared by every pair

Use $X=A_0$, $Y=B_0$, $Q=B_{\pi/2}$ and $J=XY$. For Bob's $i$th pair $\pm\beta_i$ and Alice's pairs $\pm\theta,\pm\gamma_i$, write

$$
r_i=\Pr(J=1, B_{\beta_i}=B_{-\beta_i}=-X),\qquad
d(\theta)=\Pr(J=-1,A_{-YQ\theta}=Y).
$$

Define

$$
B_i=C\cos\beta_i,\quad V_i=S\sin\beta_i,\quad K_i=C+2B_i,
$$
$$
H_i=(C-B_i)\cos\gamma_i+V_i\sin\gamma_i,\qquad
\delta_i=2-C-B_i-H_i.
$$

**Joint inequality.** With $x=\cos\theta$, $y=\sin\theta$, every model on these settings satisfies

$$
r_i\ge \frac{K_i(x-1)+Sy}{2}-\frac34\delta_i
       +\left|d(\theta)-\frac{\delta_i}{4}\right| . \tag{1}
$$

In particular for $n$ pairs, writing $\bar K$ for their mean and $M$ for a median of the $\delta_i$, we obtain

$$
\sum_i r_i\ge
\frac{n}{2}(\sqrt{\bar K^2+S^2}-\bar K)
-\frac34\sum_i\delta_i+\frac14\sum_i|\delta_i-M| . \tag{2}
$$

Here Alice's list must include the pair $\pm\theta$ with $(\cos\theta,\sin\theta)=(\bar K,S)/\sqrt{\bar K^2+S^2}$. For another common angle retain $n[\bar K(x-1)+Sy]/2$ instead. Indeed a median minimizes total absolute deviation. For a sublist use its own mean and median, with the same requirement on Alice's angle.

**Proof of (1).** Drop the index. For each assignment put

$$
A_{\pm\theta}=Ya\pm g,\qquad A_{\pm\gamma}=Yc\pm k,\qquad
B_{\pm\beta}=Xb\pm h.
$$

Each pair of coefficients is one of $(\pm1,0),(0,\pm1)$. Let $I,W$ be the indicators of the events defining $r,d(\theta)$ respectively. With $H'=c-Jcb+kh$, $\delta'=2-J-b-H'$, we claim

$$
4I\ge -6+J+2a-b+4Jab+3H'+2gQ+|4W-\delta'| .
$$

The right side increases with $H'$, which is at most $1-Jb$. Substitute that bound and put $E=a-gQ$, $F=a+gQ$, both signs. For $J=1$ the right side becomes $-2-4b+2F+2b(E+F)$. For $b=1,0,-1$ its maxima are $0,0,4$ respectively. For $J=-1$, $W=(1+E)/2$ and the right side becomes

$$
-4+2b+(2-2b)F-2bE+2|E+b|\le0,
$$

using $F\le1$ and $|E+b|=1+bE$. This proves the claim. Take expectations and use $\mathbb E H'=H$, $\mathbb E\delta'=\delta$ and convexity of absolute value.

## A strict increase even over the highest single-pair bound

Now take $\beta\in[0,\pi/2]$. Let $B=C\cos\beta$ vary in $[0,C]$, set $V=S\sin\beta$ and take $\gamma$ maximizing $H$, so

$$
H=\sqrt{(C-B)^2+V^2},\quad \delta=2-C-B-H,\quad
K=C+2B,\quad R=\sqrt{K^2+S^2},\quad f(B)=\frac{R-K}{2}-\frac34\delta.
$$

At $B=C$ take any $\gamma$. Dropping the absolute value and maximizing over $\theta$ yields $r\ge f(B)$, using $\theta=\arctan(S/K)$. Let $B_*$ maximize $f$ over $[0,C]$. It is interior. Indeed the endpoint values are negative and at $B=1-S$ the [previous theorem](EXTENDED.md) gives a positive value already with $\gamma=\beta$ (the estimate $R-K\ge2p/3$ there is strict, with $p=(1-C)/2$).

Take the common angle $\theta=\arctan(S/(C+2B_*))$. Then

$$
0=f'(B_*)=\frac{K_*}{R_*}-1-\tfrac34\delta'(B_*),
$$

so $\delta'(B_*)<0$. At this fixed $\theta$ the part of (1) preceding the absolute value has value $f(B_*)$ and derivative zero at $B_*$. Use $B_*$ and $B_*+h$ with their respective maximizing $\gamma$ values. For sufficiently small $h>0$ the two-angle bound is

$$
r_1+r_2\ge 2 f(B_*)+\tfrac14|\delta'(B_*)|h+o(h)>2 f(B_*).
$$

Take $B_1=B_*$ and $B_2=B_*+h$. Alice uses zero, both pairs $\pm\gamma_i$ and both inner pairs $\pm\arctan(S/K_i)$. Bob uses the two axes and $\pm\beta_1,\pm\beta_2$. We next show that each pair separately can attain its individual optimum on that Alice menu and that a joint model exists for all sufficiently small $h>0$. The strict inequality then excludes every joint model with both rates at most $f(B_*)$.

## Why both individual bounds are sharp

First, $B_*<1-S$. Write $B_{\rm ref}=1-S$. On $[B_{\rm ref},C)$, $\delta''=S^4/(C^2 H^3)>0$. Put $N=C-B_{\rm ref}+S^2B_{\rm ref}/C^2$. At $B_{\rm ref}$, both $N,H\ge S$ since $1-C=S^2/(1+C)$ and $C>S$. There

$$
H^2-N^2=\frac{S^2}{C^2}\left[(C-B_{\rm ref})^2-\frac{S^2 B_{\rm ref}^2}{C^2}\right]\le S^5/C^2.
$$

Indeed the bracket is $2S^3/(1+S)-2S(1-C)+(1-C)^2\le S^3$ using $S^2/2\le1-C\le S^2$. Hence $-\delta'(B_{\rm ref})=1-N/H\le S^3/(2C^2)$. Throughout $[B_{\rm ref},C)$,

$$
f'(B)\le -S^2/18+3S^3/(8C^2)<0
$$

because $R\le3$. This proves the asserted location.

For every $0<B\le1-S$ with $f(B)>0$, the [single-pair construction](EXTENDED.md#a-common-distribution-for-bob) works with $r=f(B)$, $\delta$ and $H$ as above. Here are the bounds needed to extend that construction. Set

$$
t=p-\delta/4+r,\quad w=H-2t,\quad m=1-H+t.
$$

The identities $2t=R-3+2H$, $R=1+2m$ still hold. We have $0\le\delta\le4p$. The upper bound follows from $H\ge C-B$, and the lower follows from $4(1-C)(1-B)\ge V^2$. Therefore $0<t\le p+S^2/(4C)<0.51S^2$.

Write $L=1-B$. Then $w=L+\delta-(R-K)\le L$, since $r>0$. Also $KL\ge2.7 S$ by checking the two endpoints of this concave quadratic on $[0,1-S]$. Thus $w\ge L(1-S/5.4)$. The ratio $V/L$ is increasing up to $B=C^2$, which exceeds $1-S$. Consequently $2V/L\le 2\sqrt{2S/(1+S)}<0.95$ and $w\ge2V$. The remaining condition on the five probabilities in the earlier table is $m\ge\delta/4$.

This follows throughout the positive range. At $B=0$ we have $\delta=2p$ and $\delta'=-1+C<0$. Convexity gives $\delta(B)\ge2p-2pB$. Since $R-K\le S^2/(2C)$ and $r>0$, $\delta< S^2/(3C)$, whence $B>1-(1+C)/(3C)>0.3$. Thus $m\ge(C+0.6-1)/2>0.29$.

The earlier completion of Alice's pairs uses $m+t\ge B$, $2V\le w$, $(C-B)x+Vy\le H$, the half-angle Cauchy–Schwarz bound for $2-H$ and $Kx+Sy\le R=1+2m$, all unchanged. Its final needed bound holds since

$$
Bx+(S+V)y\le \sqrt{(1-S)^2+4S^2}\le1-1.02S^2\le1-2t .
$$

This verifies the claimed attainability for arbitrary additional Alice pairs in the first quadrant and their negatives. By continuity, both $B_1,B_2$ are in the positive range just treated for sufficiently small $h>0$.

## A common model exists

Keep $C,S$ fixed. Start at $B=B_1$, $V=V_1$. We first build signs $T_\pm$ whose products with Alice at angle $u$ have means

$$
\mathbb E[A_uT_\pm]=\lambda(B\cos u\pm V\sin u)
$$

for some $\lambda>1$. Bob's axis signs $Y,Q$ keep their original correlations. The two extra signs are intermediate random variables. They need not correspond to unit directions.

To do this, replace $B,V$ by $\lambda B,\lambda V$ in the construction above, recomputing $K,R,H,\delta,r,t,w,m$ by the displayed formulas. The five masses still sum to one and give $\mathbb E J=C$ and $\mathbb E b=\lambda B$ by substitution. We check that the [completion of Alice's responses](EXTENDED.md#completing-alices-entire-menu) continues to apply.

At $\lambda=1$ all five masses are strictly positive. Indeed $r>0$, $m>\delta/4$ and $w>2V$ by the preceding estimates. Also $0<\delta<4p$ since $H>C-B$ and $4(1-C)(1-B)>2S^2(1-B)\ge V^2$. We need the additional strict bounds

$$
0<B<C,\qquad 0<V<S,\qquad m+t>B,
$$
$$
\sqrt{(C+B)^2+V^2}+H<2,\qquad
\sqrt{B^2+(S+V)^2}<1-2t .
$$

For $m+t>B$ use $R-K>3\delta/2$ in the formula for $w$. The last inequality follows from $t<0.51S^2$ and the preceding estimate. To prove the bound by $2$, write $l=\cos(\beta_1/2)$ and $n=\sin(\beta_1/2)$. The sum $\sqrt{(C+B)^2+V^2}+H$ is twice the scalar product of two unit vectors

$$
(l,n),\qquad
\left(\sqrt{C^2l^2+S^2n^2},\sqrt{C^2n^2+S^2l^2}\right).
$$

They differ since $l>n$ and $S>0$.

All these strict inequalities persist for some $\lambda>1$ close to one. The remaining bounds in the completion hold for every first-quadrant $(x,y)=(\cos u,\sin u)$, including equality cases. In the recomputed formulas,

$$
Cx+Sy\le1,\qquad (C-\lambda B)x+\lambda Vy\le H,\qquad
Kx+Sy\le R=1+2m
$$

by the definitions of $H,R$ and the identity for $m$. This proves the required sign construction without shrinking Alice's menu.

Finally for $i=1,2$ set

$$
a_i=\frac{V_i}{\lambda V_1},\qquad
b_i=\frac{B_i-B_1V_i/V_1}{C}.
$$

Both coefficients are nonnegative because $B_i\ge B_1$ and $V_i\le V_1$. Their sum is $1/\lambda<1$ at $h=0$, so it stays below one for all sufficiently small $h>0$. For each of Bob's settings $\pm\beta_i$ use $T_\pm$ with probability $a_i$, the strong-axis sign $Y$ with probability $b_i$ and an independent fair sign otherwise. These choices can all be drawn before the settings. The resulting signs are fair and give exactly $B_i\cos u\pm V_i\sin u$ against every Alice setting. This supplies a single local model for the two pairs whose separate optima are incompatible.

## A sharp rational joint test

Take $C=1200/1201$, $S=49/1201$. Alice includes $0$ and three pairs with positive half-angle tangents $1/145,1/7,1/5$. Bob includes $0,\pi/2$ and two pairs with half-angle tangents $1/7,1/10$. Use the first Alice pair for $\theta$ and the next two for $\gamma_1,\gamma_2$ respectively.

| Bob pairs retained | Exact minimum sum of reversals |
|---|---|
| First | $2955839/31565282500$ |
| Second | $1338754/16578086369$ |
| Both | $1844856369/10361303980625$ |

The first two values meet (1) with the absolute term omitted. The last meets the fixed-angle version of (2). Their strict excess is $14413/3942282500$. In particular sharing the assignment changes the minimum even though each chosen pair of settings has the same prescribed joint frequencies in the separate and combined experiments.

Run `python3 -IBS planes_coupling.py`. The replay checks all 512 pointwise assignments and solves three rational linear systems on supplied supports of 15, 15 and 22 classes. It verifies positive masses, every joint probability and equality with the stated lower bounds. No numerical solver is needed. These are prescribed tables from the problem. No reading of the repair law or physical clock is used.
