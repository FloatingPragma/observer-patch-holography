# How many scalar signals does a volume reading retain?

**[PC-006464](https://openrsi.foundation/openrsi-physics/commons/p/PC-006464/) · supporting argument for the [volume switch](VOLUME.md).** Use exactly the [operator, frequency and sector conventions](BRANCH.md#the-readings-on-one-sector) there. In particular the operator $K$ is nonnegative self-adjoint with the stated action on finite sequences. This proof uses the harmonic-lapse coefficients throughout. For context see the spectral analysis of the related APS operator by [Kamiński and Lewandowski](https://arxiv.org/abs/0709.3120).

* Every fixed finite volume window has probability tending to zero at both scalar ends, for every normalized preparation.
* In a half-chain one resolved site supplies a cyclic vector. On a connected two-sided chain any adjacent pair supplies a cyclic family with spectral multiplicity two almost everywhere on $(0,\infty)$. A single site then misses some preparations entirely, even with coherent access to every scalar date.

Here a cyclic family means that bounded spectral functions of $K$ applied to its vectors have dense linear span. By truncating polynomials on growing spectral intervals this span contains all polynomial orbits in its closure. An endpoint on a half-chain, or two adjacent sites on either chain, generate all finite sequences by the three-term recurrence.

## Transfer along one tail

Use $v>4$ increasing in steps of four, or reflect a negative tail. For $f$ in the operator domain put $r=(K-\lambda)f$, $a_v=\sqrt v f_v$ and $W_v=(v+2)(a_{v+4}-a_v)$. The two equations are
$$
 W_v=W_{v-4}-\lambda a_v/v-r_v/\sqrt v,\qquad
 a_{v+4}=a_v+W_v/(v+2).
$$
The homogeneous matrix on $(a_v,W_{v-4})$ has determinant one and expansion
$$
 I+v^{-1}\begin{pmatrix}0&1\\-\lambda&0\end{pmatrix}+O(v^{-2}).
$$
Take $\lambda$ in any compact subinterval of $(0,\infty)$. The first-order term is skew for the norm squared $E_v=\lambda|a_v|^2+|W_{v-4}|^2$. Hence $|E_{v+4}-E_v|\le C E_v/v^2$. The products of the upper and lower factors are bounded above and away from zero after starting sufficiently far out. Invertibility absorbs finitely many earlier links. All homogeneous propagators on this tail and their inverses are uniformly bounded.

For a homogeneous sequence the exact identity
$$
 \Re(\overline{a_{v+4}}W_v-\overline{a_v}W_{v-4})
 =|W_v|^2/(v+2)-\lambda |a_v|^2/v
$$
telescopes. Starting at fixed $j$ the boundary terms cost $O(E_j)$. Replacing $|W_v|^2/(v+2)$ by $|W_{v-4}|^2/v$ costs $O(E_j/v^2)$ per term. Thus $2\lambda\sum |a_v|^2/v=\sum E_v/v+O(E_j)$. In particular, through $N$,
$$
 (c\log N-C)E_j\ \le\ \sum_{v=j}^N |a_v|^2/v\ \le\ C(1+\log N) E_j .
$$
Sums here and below run over the sector sites.

## No singular component

For $B=[\lambda-\delta,\lambda+\delta]$ use $f=1_B(K)|j\rangle$, $m=\|f\|^2=f_j$ and $\|r\|\le\delta\sqrt m$. Start a homogeneous sequence with the same pair at $j$, so $E_j\ge c m^2$. At every pair through $N$ the difference in scaled variables is bounded by
$$
 C\sum_{v\le N}|r_v|/\sqrt v\ \le\ C\sqrt{\log N}\,\|r\|,
$$
by variation of constants on the tail and Cauchy–Schwarz. Dividing the first component by $\sqrt v$ and summing its square gives an error in lattice norm at most $C\log N\,\|r\|$. The lower estimate therefore yields
$$
 \sqrt{c\log N-C}\,m\ \le\ (1+C\delta\log N)\sqrt m .
$$
Take $\log N$ within one of $1/\delta$ for small $\delta$. This gives $m\le C'\delta$ locally uniformly. The same estimate holds at $j+4$. The two scalar measures are absolutely continuous there, by covering null sets with intervals. Cyclicity extends this to the whole space. At zero a homogeneous solution has constant $W$ on the tail. A nonzero constant gives logarithmic growth of $a$, and even a nonzero constant $a$ gives a divergent harmonic sum. Vanishing on the tail forces vanishing everywhere. There is no zero eigenvector. Nonnegativity excludes a negative part.

For every site and preparation, the cross spectral measure is now absolutely continuous with finite total variation. Substituting $\omega=\sqrt\lambda$ gives an integrable density in $\omega$. Its Fourier transform tends to zero at both ends by the Riemann–Lebesgue lemma. Squaring and summing over finitely many resolved volumes proves the first prediction.

## Why a generic sector has two channels

Let $B_0:\mathbb C^2\to\mathcal H$ insert a vector at **any two adjacent sites** on a two-sided sector. Write
$$
 B_0^\dagger 1_{d\lambda}(K) B_0=M(\lambda)\,d\lambda .
$$
The upper estimate above, transported through a finite number of recurrence steps, gives a locally bounded density on positive compact intervals. We show a strictly positive local lower bound too.

Assign arbitrary values $z\in\mathbb C^2$, $\|z\|=1$, to these sites. Extend to a formal homogeneous solution $f$ in both directions. There are no broken links. The tail estimates give $|a|,|W|\le C$ uniformly in $z$ and in the same compact range of $\lambda$. Use a smooth cutoff $\chi_v=\eta(\log|v|/L)$ equal to one through $e^L$ and zero beyond $e^{2L}$, for large $L$. Then $h=\chi f$ has finite support, $B_0^\dagger h=z$ and $\|h\|^2\le CL$.

The residual is a commutator. On the positive transition tail it is
$$
 ((K-\lambda)h)_v
 =\sqrt v\sum_{\pm}(v\pm 2)(\chi_v-\chi_{v\pm4})a_{v\pm4}.
$$
The first differences of $\chi$ are $O(1/(vL))$, the second differences $O(1/(v^2L))$. Replacing $a_{v\pm4}$ by $a_v$ costs $O(1/v)$ in that factor by the bound on $W$. Cancellation of the two leading first differences gives an absolute residual at most $C/(\sqrt v L)$. Reflection gives the other tail. Thus $\|(K-\lambda)h\|^2\le C/L$.

Put $b=B_0 z$. By Cauchy–Schwarz,
$$
 1=|\langle b,h\rangle|^2\le
 \langle b,((K-\lambda)^2+\delta^2)^{-1}b\rangle
 \big(\|(K-\lambda)h\|^2+\delta^2\|h\|^2\big).
$$
Set $L=1/\delta$. The integral of $\delta/((x-\lambda)^2+\delta^2)$ against $z^\dagger M(x)z\,dx$ is bounded below by a positive constant. At Lebesgue points this tends to $\pi z^\dagger M(\lambda)z$. Taking a countable dense set of unit vectors establishes $M(\lambda)\ge cI$ almost everywhere on the compact interval. Together with cyclicity this proves multiplicity two.

For a half-chain prescribe value one at the endpoint. The one-sided equation there determines the next value. The same cutoff with a single transition tail gives the two bounds on $h$. Taking $b$ to be the endpoint vector therefore bounds the endpoint density below on positive compact intervals. Each other site has the same density times the squared modulus of a nonzero polynomial. Its density too is positive almost everywhere.

For a concrete lost signal in the spectral representation $L^2(M\,d\lambda)$, take the vector function $(-M_{12}/M_{11},1)$ on a compact positive interval and zero elsewhere. It has finite nonzero norm and is pointwise orthogonal in the $M$ inner product to the first site. Its entire first-site signal is zero. On a half-chain every site instead equals a nonzero polynomial of $K$ applied to the endpoint. Its finitely many polynomial zeros have zero measure by absolute continuity, so its orbit is cyclic too.

The estimates are sector by sector. Constants need not stay bounded when a link approaches a broken one. The [rational checks](volume.py) cover the algebra of transfer, the residual and the local inverse. The infinite-volume and limiting probability statements use the estimates above.
