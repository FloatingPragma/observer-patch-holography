# How fast must an extra rotation be?

Use the [autonomous dial test](README.md) at the prefix minimum, dimension $3m$. A noninteger displacement $z$ of the final three stops requires frequency span at least $219/74$ turns per $R$ at 0 and $152/77$ at 5. Both bounds are attained. The only numerical input to this proof is the finite set of compatible shifts at each reader. [Exact checks](size.py)

## Which shifts can contribute?

Let $K$ contain the residues $k$ modulo $m$ for which moving all three late readings by $k$ positions from their respective integer parts respects the earlier labels at every occupied position. Here the integer parts mean the offsets printed before $+z$ in the [date table](README.md#which-dates-do-the-payments-fix). The three late positions are distinct modulo $m$.

| Reader | $m$ | $K$ |
|---|---:|---|
| 0 | 74 | 4,5,12,13,16,21,25,29,32,35,37,56 |
| 5 | 77 | 1,9,12,13,14,17,18,19,20,23,25,28,41,65,75 |

Put $T=\exp(2\pi i z F)$. For every launch $a$,
$$
\langle U^k v_a,Tv_a\rangle=0\qquad(k\notin K).
$$
Indeed, advance both vectors by the integer offset of a late stop witnessing the mismatch. The second vector must return the prescribed late answer. The first returns a different early answer since $U^m v_a$ is a phase times $v_a$. This uses deterministic measurement alone.

Group the launches by that phase. One group has odd size $d=1$ or $3$. Its $md$ basis vectors span an entire eigenspace of $U^m$ and hence are invariant as a space under $F$. The $m$ eigenphases of $U$ in it have multiplicity $d$ each, by the cyclic action on each of the $d$ orbits. Represent the phases in turns by
$$
f_j=\alpha+j/m,\quad 0\le j<m,
\qquad \min F\le\alpha<\min F+1/m,
$$
where $\min F$ means the lowest frequency. In bin $j$ the actual frequencies are $f_j+n$ for nonnegative integers $n$. Write $p_{jn}$ for their multiplicities and $x=e^{2\pi iz}$. With $P_j$ the spectral projector of this bin within the group,
$$
L_j=\operatorname{Tr}(P_j T)=e^{2\pi i z f_j}D_j,\qquad
D_j=\sum_n p_{jn}x^n,\qquad \sum_n p_{jn}=d.
$$

The Fourier support of $L_j$ lies in $K$. In fact $\sum_j e^{-2\pi i k f_j} L_j$ is the trace of $U^{-k}T$ on the group. In the orbit basis this is $m$ times the sum of the displayed diagonal overlaps over its launches. Thus
$$L_j=\sum_{k\in K} c_k e^{2\pi i kj/m}.$$
This trace argument allows $F$ to mix degenerate eigenvectors.

We use the [cyclotomic Galois theorem](https://math.stanford.edu/~conrad/210BPage/handouts/cyclotomic.pdf) in both cases. A rational polynomial vanishing at one root of unity vanishes at every root of the same order. For rational sequences, vanishing Fourier coefficients therefore occur on whole orbits under multiplication of their indices by units modulo the transform length.

## Observer 5

Suppose $z$ is noninteger and $\beta<152/77$. Only $n=0,1$ are possible, hence
$$
\operatorname{Re}(e^{-\pi iz}D_j)=d\cos(\pi z).
$$
The left side is a sum of at most $2|K|=30$ exponentials in $j$ with frequencies $\pm(k-z)/77$. None is constant. After grouping coincident frequencies, a Vandermonde matrix on consecutive $j$ makes distinct exponentials, including the constant, independent. Thus $\cos(\pi z)=0$.

Now $t=2z$ is one of $-1,1,3,5$ by the strict date bounds. Each $D_j$ is an odd integer. At bin $k$ the Fourier coefficient of $L$ is proportional to
$$\sum_{j=0}^{76} D_j e^{-2\pi i(2k-t)j/154}.$$
Nonzero coefficients must fill whole classes of $k$ with equal $\gcd(2k-t,154)$. Enumerating the four values of $t$ gives just one class wholly in $K$, the singleton $k=41$ for $t=5$. Since $D_j$ is nonzero, this forces $D_j$ to alternate in sign, by $(41-5/2)/77=1/2$. But at $j=75,76$ no lift by one is allowed under the strict width bound. Both values equal $d$. This contradiction proves the lower bound.

## Observer 0

Suppose $z$ is noninteger and $\beta<219/74$. Only lifts $0,1,2$ occur. In the final three bins $j=71,72,73$ even lift 2 is excluded. Write $p_n=p_{jn}$ within one bin, $c=\cos(2\pi z)$, $r=2+2c$. Then
$$
|L_j|^2=|D_j|^2=d^2+2(c-1)(A_j+r B_j),\quad
A_j=p_1(d-p_1)\in\{0,2\},\quad B_j=p_0p_2 .
$$
The support of $|L|^2$ lies in the difference set $K-K$, missing 15, 18, 48 and 37 modulo 74. Since $c\ne1$, those four coefficients of $A+rB$ vanish.

**Constant magnitude.** If $r$ is rational, the orbits of 15, 18 and 37 cover all nonzero modes. Thus $|L|$ is constant. For irrational $r$, the same conclusion follows in three steps.

1. At mode 18 both coefficients of $A$ and $B$ must vanish. Otherwise $r=-\widehat A(18)/\widehat B(18)$ lies in the 74th cyclotomic field. The automorphism raising the primitive root to power 15 sends this ratio to the identical one at $48=18\cdot15\bmod74$. The order of 15 modulo 74 is 36, the full group size. It would fix $r$ under the entire group, making it rational. Consequently both sequences vanish in every nonzero even Fourier mode.
2. At 37 the coefficients are rational, so both vanish separately. The first step makes $A_j+A_{j+37}$ constant. A sum of two would give total 74, split equally between even and odd indices by the zero at 37. A sum of 37 over even indices is impossible for even entries. The pair sum is therefore zero or four, so $A$ is constant.
3. If $r$ is irrational it is nonzero. The missing mode 15 now forces the coefficient of $B$ there to vanish. Conjugacy kills the remaining odd modes and $B$ is constant too.

**One surviving frequency.** Every subset of $K$ of size at least two has a nonzero difference made by exactly one ordered pair in that subset. The replay checks all $2^{12}-13=4083$ subsets. Applied to the support of $L$, that difference would give a nonzero Fourier coefficient of $|L|^2$, a single product $c_k\overline{c_l}$. Hence at most one frequency survives.

In the last three bins $D_j$ is a sum of an odd number of terms from $\{1,x\}$ and cannot vanish. So one frequency $k$ survives, and the three $D_j$ have constant ratio $e^{2\pi i(k-z)/74}$. They lie both on a circle of positive radius and on the line through $d$ and $dx$. There are at most two distinct points. The ratio must be $1$ or $-1$, forcing integer $z$ since 74 is even. This proves the bound.

## Boundary clocks

Use the untwisted position shift $S$ of the prefix construction. In its Fourier bin $j$ give each of the three sectors frequency $l_j/m$, where $l_j$ is the unique member of $0,q,\ldots,q(m-1)$ congruent to $j$ modulo $m$. These lifts implement $S$ at one $R$.

* At 0 take $q=3$ and $z=1/3$. The added rotation is $S^{25}$ since $3\cdot25\equiv1\bmod74$. The span is $219/74$.
* At 5 take $q=2$ and $z=5/2$. The added rotation is $S^{41}$ since $2\cdot41\equiv5\bmod77$. The span is $152/77$.

Both shifts belong to the appropriate $K$, so the decoder can assign every required late answer. These are separate sharpness witnesses. The [joint control](README.md#the-last-three-readings-test-the-calibration) uses a common $z$ with a wider band.
