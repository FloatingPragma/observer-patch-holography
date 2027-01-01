# The joint reversal minimum for six Bob settings

**2a · Partial theorem for [Physics Commons PC-91359](https://openrsi.foundation/openrsi-physics/commons/p/PC-091359/) · [Exact polynomial certificate](planes_six.py)**

Alice and Bob compare one chosen sign each per trial with product mean $C\cos u\cos v+S\sin u\sin v$. In a local model all signs can be sampled in advance of the choices. On a string where the strong-axis answers agree, call it a reversal at Bob's $\pm\beta$ if both answers are opposite the common sign. This is a statistic of the proposed joint assignment. The constraints on it come from the observers' product means alone.

[The joint inequality](COUPLING.md) gave a lower bound and one finite sharp instance. Here the bound is sharp against **every additional Alice direction** for a continuous family of six-setting Bob menus reaching arbitrarily small positive $S$. The exact minimum exceeds the sum of the separate minima throughout the family. The prior [chord test](CHORDS.md) addresses existence on separated menus. The new question here is whether two separately optimized assignments can share the same records. This does not settle arbitrary Bob lists or establish any behavior of the repair law.

The [community interval proof](https://github.com/OpenRSI-Foundation/physics-commons/issues/16065) reports locality for arbitrary finite lists when $0<S\le C$ and $S/C\ge0.173$. Here $S/C\le25/312$ and Bob's list is prescribed. We use the sign hyperplanes of the [four-setting proof](https://github.com/OpenRSI-Foundation/physics-commons/issues/14906) to verify the distribution that attains the joint minimum.

## The theorem

For $0<t\le1/5$ set
$$
C=\frac{1-t^4}{1+t^4},\qquad S=\frac{2t^2}{1+t^4},\qquad
\tan(\beta_1/2)=t,\qquad \tan(\beta_2/2)=7t/10.
$$
Bob takes $0,\pi/2,\pm\beta_1,\pm\beta_2$. Define
$$
B_i=C\cos\beta_i,\quad V_i=S\sin\beta_i,\quad
H_i=\sqrt{(C-B_i)^2+V_i^2},\qquad \delta_i=2-C-B_i-H_i,
$$
$$
K=C+B_1+B_2,\qquad K_i=C+2B_i,\qquad
R=\sqrt{K^2+S^2},\qquad R_i=\sqrt{K_i^2+S^2}.
$$
Alice takes $0$ and the positive and negative versions of
$$
\theta=\arctan(S/K),\quad
\theta_i=\arctan(S/K_i),\qquad
\gamma_i=\arctan(V_i/(C-B_i)),\quad i=1,2.
$$
She may add any finite list of further directions.

**Result.** A common local assignment exists. Write $r_i$ for the probability of reversal at pair $i$, including the requirement of axis agreement. Then
$$
\min(r_1+r_2)=R-K-\delta_1-\delta_2/2=:D.
$$
Keeping the same Alice settings but deleting the other Bob pair gives the individual minima
$$
f_i=\frac{R_i-K_i}{2}-\frac34\delta_i,\qquad
D>f_1+f_2,\quad f_1,f_2>0.
$$

The joint lower bound follows from [inequality (2)](COUPLING.md#one-probability-shared-by-every-pair), since $\delta_2\ge\delta_1$ as checked below. The individual lower bounds use (1) there at $\theta_i$ with its absolute term dropped.

## A law on Bob's signs attaining the joint bound

Before a final fair flip take Bob's axis sign to be $+1$, Alice's to be $J$. Draw $(J,u,v)$ according to the table. The two outer pairs have answers $u\pm h_1$, $v\pm h_2$. A zero coordinate uses an independent fair sign for its $h_i$, and a nonzero coordinate uses $h_i=0$. Bob's weak-axis sign $Q$ is independently fair.

Put $p=(1-C)/2$, $a=D/4$, $q=7t^6/10$, $e=t^2/2$ and
$$
w_1=H_1-2(2a+q+p-\delta_1/4),\qquad
w_2=H_2-2(2a-q+p-\delta_2/4).
$$

| $J$ | $u$ | $v$ | Probability |
|---|---|---|---|
| 1 | −1 | −1 | $a$ |
| 1 | −1 | 0 | $a+q$ |
| 1 | 0 | −1 | $a-q$ |
| 1 | 0 | 0 | $e$ |
| 1 | 0 | 1 | $w_1-a+q-e$ |
| 1 | 1 | 0 | $w_2-a-q-e$ |
| −1 | −1 | −1 | $p-\delta_2/4$ |
| −1 | −1 | 1 | $(\delta_2-\delta_1)/4$ |
| −1 | 1 | 1 | $\delta_1/4$ |
| 1 | 1 | 1 | remainder |

The certificate checks nonnegativity and the identities
$\mathbb E J=C$, $\mathbb E Ju=B_1$, $\mathbb E Jv=B_2$.
These give Alice's strong-axis comparisons. The first three rows contribute $2a+(a+q)+(a-q)=D$ reversals in expectation.

## Why all of Alice's comparisons fit at once

Let $Z=(1,Q,u+h_1,u-h_1,v+h_2,v-h_2)$ be Bob's vector. By choosing any conditional sign mean $m\in[-1,1]$ given the sampled data, Alice can realize exactly the convex set of vectors $\mathbb E[mZ]$. Its support in direction $n\in\mathbb R^6$ is $\mathbb E|n\cdot Z|$. Thus checking all of Alice's angles is equivalent by separation to
$$
\mathbb E|n\cdot Z|\ge
\sqrt{(AC+bB_1+cB_2)^2+(GS+hV_1+kV_2)^2}. \tag{1}
$$
Here $A,G$ are the first two entries of $n$, and $b,h$ are the sum and difference of the next two, with $c,k$ the sum and difference of the last two. The right side maximizes the required scalar product over Alice's angle. At fixed $J,u,v$ the left side averages
$$
\max\big(|A+bu+cv|,\,|G+h\epsilon\mathbf1_{u=0}+k\eta\mathbf1_{v=0}|\big)
$$
over independent fair signs $\epsilon,\eta$. This follows by averaging over the simultaneous reversal of $Q,h_1,h_2$ and using $\epsilon=Qh_1$, $\eta=Qh_2$ where the respective coordinate is active.

When (1) holds, sample each of Alice's remaining signs independently conditional on the same pre-sampled data, using a mean that realizes its target vector. The final simultaneous fair flip of both strings gives unbiased signs with all requested product means.

**Finite support test.** As in the [four-setting proof](https://github.com/OpenRSI-Foundation/physics-commons/issues/14906), partition coefficient space by the hyperplanes $n\cdot z=0$ for every sign vector $z\in\{\pm1\}^6$. On each closed cone the left side of (1) is linear and the right side subadditive and positively homogeneous. The cones contain no lines because the sign vectors span. Checking their extreme rays suffices.

Each ray lies on five independent sign hyperplanes. The signed minors of these five rows give an integer vector on its line. Every nonzero minor is a multiple of $16$ by subtracting the first row of the minor from each other row. Its magnitude is at most $5^{5/2}<56$ by Hadamard's inequality. Thus every entry of a primitive ray has magnitude at most three. The replay enumerates sorted absolute tuples in $\{0,1,2,3\}^6$ with gcd one and rank five on their orthogonal sign rows. There are seven. Taking all permutations and signs then quotienting by independent reversals of $(A,b,c)$ and $(G,h,k)$ gives 1,635 tests of (1). The two reversals preserve both sides by the independent fair signs.

## Why the single-pair lower bounds also attain equality

Use the [single-pair construction](EXTENDED.md#a-common-distribution-for-bob) separately for each pair. Here $0<S<0.08$, $C>0.99$,
$1-B_i\ge0.49 S$ and $V_i\le0.4S$. For the second pair the ratio $(1-B_2)/S=(0.49+t^2)/(1+0.49t^2)$, and $1-B_1=S$. Also $0\le\delta_i\le4p$ by the nonnegative masses in the negative-$J$ rows.

Use the earlier parameters
$$
T=p-\delta_i/4+f_i,\quad w=H_i-2T,\qquad m=1-H_i+T=(R_i-1)/2.
$$
We have $0<T\le p+S^2/(4C)<0.51S^2$ and $m>0.8$ since $B_i\ge1-S$. The identity
$w=1-B_i+\delta_i-(R_i-K_i)$
gives $w\le1-B_i$ since $f_i>0$. It also gives $w\ge0.49S-S^2/(2C)>0.4S\ge V_i$. This verifies the five masses. The earlier bound on the two nonzero classes holds since
$$
B_i x+(S+V_i)y\le\sqrt{(1-0.49S)^2+(1.4S)^2}\le1-1.02S^2\le1-2T
$$
for $x^2+y^2=1$. The remaining bounds from the earlier proof use $H_i$ at its maximum and the half-angle Cauchy–Schwarz inequality for $2-H_i$.

One detail of the earlier zero-class allocation needs relaxing, since we only have $w\ge V_i$. In the notation of [that allocation](EXTENDED.md#completing-alices-entire-menu), write $T'=V_i y$, $U=Sy$ for a first-quadrant Alice direction. The two nonzero classes have remaining capacity $L$, and the zero class needs strong contribution $A_z$. The earlier proof of $A_z+T'\le w$ still works, using $T'\le w$ when $A_z=0$. Its other bound is $U\le L+w-\max(A_z,T')$. Choose $G=\max(0,U-L)$ and use signed contributions $(G\pm T')/2$ on the two halves. Each absolute value is at most $w/2$ since $G+T'\le w$. Their absolute sum is $\max(G,T')\le w-A_z$. Thus $A_z$ fits and $0\le U-G\le L$. This verifies the separate constructions, with reflections and antipodes handling all angles.

## Exact polynomial verification

Run `python3 -IBS planes_six.py`. The standard-library replay multiplies all quantities in each linear combination by the common positive denominator
$$
(1+t^4)(1+t^2)(100+49t^2).
$$
The only remaining radicals come from $H_1,H_2,R,R_1,R_2$. For each, after removing the leading even power of $t$ under the root, match the square through degree 18, then add and subtract a constant times $t^{19}$. Squaring verifies both inequalities and positivity verifies the lower polynomial. These are proved bounds, independent of convergence of a series.

For a polynomial $P$ of degree $m$ the certificate checks nonnegative coefficients either directly or after the transformation
$$
[5(1+z)]^m P\left(\frac{z}{5(1+z)}\right).
$$
This covers $0\le t<1/5$, and continuity includes the endpoint. In strict checks the polynomial is nonzero and evaluated separately at $1/5$. Consequently its value is positive throughout $0<t\le1/5$.

Apply lower bounds with the sign of each coefficient to the ten masses and to the left side of (1). For (1) verify nonnegativity and square before comparing to the polynomial right side squared. If the left side is a single positive multiple of one radical, compare squares directly. Finally the same polynomial method checks $f_i>0$ and
$$
4(D-f_1-f_2)=\delta_2-\delta_1+4R-2R_1-2R_2>0.
$$
This verifies the full interval. No optimization routine, sampling grid or external data is required.
