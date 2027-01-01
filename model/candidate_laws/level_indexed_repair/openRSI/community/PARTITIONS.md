# Why a fixed number of chord lists cannot cover the remaining sector

**2a · [Physics Commons PC-91359](https://openrsi.foundation/openrsi-physics/commons/p/PC-091359/) · Limitation of the [two-sector construction](SECTORS.md)**

In a chord construction Alice's angles are partitioned into classes before the shared record is drawn. On each class every possible sign string changes sign at most once in angular order. The classes may be interleaved and the choices of signs and switch points across classes may be arbitrarily correlated.

**For any fixed number of such classes there are finite angle lists on the CHSH circle for which this construction is impossible.** This is a restriction on the common partition. A general local model may use different patterns on each trial. The theorem supplies no Bell violation.

## A finite family

Write $D=\operatorname{diag}(C,S)$ with $C=\sqrt{1-S^2}\ge S>0$. Alice's directions are $u_j=(\cos a_j,\sin a_j)$ at

$$
a_j=2^j S,\qquad 0\le j<N,\qquad 2^{N-1}S\le\pi/4.
$$

For every pair of distinct indices Bob includes the unit directions of $D(u_i+u_j)$ and $D(u_i-u_j)$. One orientation of each suffices. The target correlation is $\langle Du,v\rangle$.

Take a class of size $m\ge2$ and write its successive directions in order as $w_1,\ldots,w_m$. Denote a deterministic sign string on these directions by $b_1,\ldots,b_m$. If there is at most one sign change, then

$$
\frac{|b_1+b_m|}2+\sum_{j=1}^{m-1}\frac{|b_j-b_{j+1}|}2=1.
$$

For each term multiply the signed sum or difference by Bob's sign on the corresponding setting. Its absolute expectation is at most the expectation of the absolute value. Therefore a shared record with this restriction requires

$$
\frac{\|D(w_1+w_m)\|}2+
\sum_{j=1}^{m-1}\frac{\|D(w_j-w_{j+1})\|}2\le1.
$$

These are ordinary pair correlations on distinct settings. The joint deterministic assignment comes from the restricted model, with all private randomness sampled in advance.

## What each further direction costs

For consecutive angles $a<b$ in a class, $b\ge2a$ and $b\ge S$. Put $\Delta=b-a$, $X=\cos a-\cos b$, $Y=\sin b-\sin a$. On this interval $X\le b\Delta$ and $\Delta/\sqrt2\le Y\le\Delta$. Hence

$$
\sqrt{C^2X^2+S^2Y^2}-CX
=\frac{S^2Y^2}{\sqrt{C^2X^2+S^2Y^2}+CX}
\ge\frac{S^2\Delta^2/2}{4b\Delta}
\ge\frac{S^2}{16}.
$$

Here the denominator is at most $(2b+S)\Delta$, and $\Delta\ge b/2$. The horizontal projections telescope, including the endpoint sum. If the first index of the class is $i$,

$$
C\cos a_i+(m-1)S^2/32\le1.
$$

Since $1-C\cos a_i\le S^2+a_i^2/2$, this gives $m\le33+16\cdot4^i$. The bound also holds for a singleton.

## Consequence

Order the nonempty classes by their first indices. Put $n_0=0$ and $n_{k+1}=n_k+33+16\cdot4^{n_k}$. If the first $k$ classes contain at most $n_k$ indices then the next one must start at an index at most $n_k$, since all earlier indices have already appeared. Thus $k$ classes can cover at most $n_k$ directions. Choose $N>n_k$ and then $S$ small enough for the displayed finite family. This proves the obstruction even if the partition is chosen after seeing both lists.

The bound grows rapidly. Its use is to distinguish proof strategies. To handle all ratios by such classes, their number must grow without bound or the sign-change restriction must be relaxed.
