# Which joint records fit a finite thermal system?

**2a · [Physics Commons PC-008733](https://openrsi.foundation/openrsi-physics/commons/p/PC-008733/).** An observer samples m Hermitian probes on n equally spaced dates. Include both quadratures of every correlation, even between different probes. There is an **exact test** of whether one finite thermal model can return the whole table. Its answer is independent of the chosen positive temperature. Additional information about bandwidth, dimension or the measurement operations can change the answer.

[Qian's contribution](https://github.com/OpenRSI-Foundation/physics-commons/issues/19243) bounds the number of gaps and approximates a scalar thermal correlation on an interval. Here we fit a joint table exactly on a grid, leaving interpolation free. We do not impose the multiplication rules of the probes. The [repeat experiment](REPEAT.md) shows why the operations matter.

## What the observer hands over

Let $\Delta>0$ be the spacing on the observer's calibrated clock. A record has indices $(j,a)$ for $0\le j<n$ and $1\le a\le m$. A fit at fixed $0<\beta<\infty$ consists of one finite Hamiltonian H and centered Hermitian observables $A_a$, with
$$
 \rho=e^{-\beta H}/\operatorname{Tr}e^{-\beta H},\qquad
 A_a(t)=e^{iHt/\hbar}A_ae^{-iHt/\hbar},\qquad
 K_{ja,kb}=\operatorname{Tr}\rho\,A_a(j\Delta)A_b(k\Delta).
$$
No symmetrization is allowed. Pool instruments only when this common preparation, clock and observable identification is warranted.

**Theorem.** An exact fit exists precisely when

1. K is Hermitian positive semidefinite.
2. The blocks depend only on $k-j$.
3. Whenever $Kc=0$, also $K\bar c=0$.

For rank $r>0$, at most $r+1$ levels suffice. In this construction **every** real linear combination A of the probes with nonzero variance can simultaneously obey
$$
 \frac{\operatorname{Tr}\rho A^2}{\|A\|^2}>v_0
$$
for any specified $0<v_0<1$. The zero table needs one level. If only test 3 fails, arbitrarily accurate fits still exist with the same $r+1$ bound and range guarantee.

Without the range requirement, $mn$ levels suffice for all exactly attainable tables when $mn\ge2$. For one probe and $n\ge2$, the worst case among **positive definite** tables is exactly n. With $v_0=1/2$ it is exactly $n+1$ in the [cold regime](VISIBILITY.md#the-finite-comparison-at-177-dates), including n = 177 at $2\pi\beta\hbar/((n-1)\Delta)=900$. These results allow complex correlations. The [real subproblem](REAL.md) has a smaller unrestricted worst case for $n\ge5$.

**Example.** On two dates let $K_{00}=K_{11}=1$ and $K_{01}=i$ for one probe, with $K_{10}=-i$. A null vector is $(-i,1)$ and its conjugate is not null. No exact fit exists. A single high transition with phase i and tiny reverse weight approaches the table with two levels.

## Necessity and a finite bandwidth test

K is a Gram matrix for the inner product $\operatorname{Tr}\rho B^*C$. Stationarity gives test 2. Since $\rho$ has full support, a zero norm of $\sum c_{ja} A_a(j\Delta)$ forces the operator itself to vanish. Take its adjoint to obtain test 3.

Write $R=\exp(\beta(E_{\max}-E_{\min}))$. In the energy basis the squared norms of an operator and its adjoint exchange the weights $\rho_u,\rho_v$ on each entry. Thus
$$
 \bar K\preceq R K,\qquad K\preceq R\bar K .
$$
For a measured Hermitian matrix M within operator norm $\epsilon$ of K and any fixed unit vector c,
$$
 R(c^*Mc+\epsilon)\ \ge\ c^*\bar M c-\epsilon .
$$
One nearly null combination can bound the energy span in the observer's units. In the two-date example a fit within $\epsilon<1$ requires $R\ge(2-\epsilon)/\epsilon$. With fixed spacing, phase matching can impose further restrictions.

## Constructing a common Hamiltonian

Use inner products conjugate-linear in the first argument. Put $s=\beta\hbar/\Delta$.

**1. Build the shift.** Take Gram columns $v_{ja}$ for K in dimension r. The map $v_{ja}\mapsto v_{j+1,a}$ for $j<n-1$ preserves all inner products on its domain by test 2. It extends to a unitary U by matching orthonormal bases of the complements. Thus $v_{ja}=U^jv_{0a}$.

Make these choices continuous for nearby matrices M satisfying 1 and 2 with the same kernel. Use columns of $\sqrt M$ in the fixed range. Dependencies of every sublist are fixed. Choose an independent spanning list at the first $n-1$ dates and its shifted list. Orthonormalize in the same order. At K complete each list by fixed auxiliary vectors and keep those choices while orthonormalizing nearby. Independence is open. Empty lists for n = 1 cause no difficulty.

Choose a cut on the unit circle away from the spectrum at K. Write $U=\exp(iB)$ with eigenangles in a fixed interval of length $2\pi$ starting at a strictly positive angle. The cut remains in a gap nearby, so B is continuous by the chosen branch of the logarithm. Degeneracies need no continuous choice of eigenvectors.

**2. Suppress the reverse response.** Adjoin one ground level of energy zero. On the other r levels take dimensionless Hamiltonian $B+2\pi L I$ with positive integer L. Physical energies have the factor $\hbar/\Delta$. Write $p_0$ for the ground probability. Give $A_a$ just the column $v_{0a}/\sqrt{p_0}$ from the ground to the excited subspace and its adjoint. It is centered. At date j its Heisenberg column is $v_{ja}/\sqrt{p_0}$.

With V the matrix of columns $v_{ja}$ before scaling, the thermal table is
$$
 M+E_L(M),\qquad E_L(M)=e^{-2\pi Ls}\ \overline{V^* e^{-sB} V}.
$$
The ground row gives M. The other rows give precisely the conjugated reverse term. It is positive semidefinite, block Toeplitz and has norm at most $e^{-2\pi Ls}\|M\|$. Its kernel contains the conjugate of the kernel of M. This proves the approximation statement with $M=K$. For any real combination with column v, the squared operator norm is $\|v\|^2/p_0$ and the variance is at least $\|v\|^2$. Since $p_0\ge1/(1+r e^{-2\pi Ls})$, the simultaneous range assertion follows.

**3. Remove the error exactly.** Suppose test 3 holds. Work in the real vector space of Hermitian block Toeplitz matrices annihilating $\ker K$. A sufficiently small closed ball there about K is positive on its range and has the same kernel throughout. Every sublist of Gram columns keeps its rank because the kernel is fixed. Use a ball within the continuity neighborhood of step 1. The reverse term belongs to this same space by test 3. For sufficiently large L the continuous map
$$
 M\longmapsto K-E_L(M)
$$
takes the ball into itself. Brouwer's fixed point theorem gives an M whose thermal table is exactly K. The trial variances can move with M. The final variances are the prescribed ones. The same L can enforce the chosen visibility.

## Saving a level without a range bound

For a singular table the preceding dimension bound is already at most $mn$. For positive definite K let d be a real unit column constant across dates, for example the first channel repeated with normalization. For each positive definite trial M near K put
$$
 a=(d^*M^{-1}d)^{-1},\qquad P=M-a dd^* .
$$
By factoring out $\sqrt M$, P is positive semidefinite of rank $mn-1$ with kernel spanned by $y=M^{-1}d$. Its columns on the first $n-1$ dates are independent. Otherwise y would have last block zero. Shifting y one block later to z then gives $z^*Mz=y^*My$ by the block structure and $z^*My=z^*d=y^*d=y^*My$. Positive definiteness implies $z=y$, impossible for a nonzero column shifted with zero fill.

Apply step 1 to P in a continuously varying basis of its range, obtained by orthonormalizing a fixed independent column sublist. The shift's domain has constant dimension by the preceding paragraph. Supply $a dd^*$ by adding to probe b a diagonal part $\sqrt a\,d_{0b}$ times the same centered diagonal operator of unit thermal variance. Two levels of positive probability suffice. Cross terms with the other entries vanish because those entries connect only the ground and excited subspaces. The result is M plus the continuous, uniformly small reverse term of P. Apply step 3 in the **original** full space of Hermitian block Toeplitz matrices. No kernel condition on P is needed. There are $mn-1$ excited levels and one ground. The diagonal operator need not have small norm.

## A sharp scalar lower bound with tolerance

Set $q=n-1$, $N=2^{q+1}$ and give each of the q nodes $z_j=\exp(2\pi i\,2^j/N)$, $0\le j<q$, weight $1/q$. Use moments $K_{ab}=\int z^{b-a}\,d\mu(z)$. This one-sided boundary record need not be thermal itself. Every sufficiently close normalized stationary fit must place weight near each node. Here are constants for entrywise complex error,
$$
 D=(N/2)^{q-1},\quad \delta=\frac{1}{16qnDN},\quad
 \epsilon_*=\frac1{16qD}\left(\frac{\delta}{4}\right)^{2q}.
$$
The angular arcs of radius $\delta$ are disjoint and avoid 1 and each other's inverses. Put $Q(z)=\prod_j(z-z_j)$. The moments through q determine the integral of $|Q|^2$ with error at most $4^q\epsilon_*$. Outside the arcs $|Q|\ge(\delta/2)^q$, so outside mass is at most $1/(16qD)$. The Lagrange polynomial of a node has coefficient absolute sum at most D since node separations are at least $4/N$. Its change on any arc from the centre is at most $D(q-1)\delta$. Comparing its integrals puts each arc mass within
$$
 D\left(\epsilon_*+(q-1)\delta+\frac1{16qD}\right)<1/q
$$
of $1/q$.

Select one unordered energy edge per arc, orienting it to give a phase there. No edge serves twice. Any simple cycle requires a signed sum of distinct powers of two to vanish modulo N up to angular error at most $q\delta$. The largest power dominates the sum of all smaller ones. The absolute sum is below N and a nonzero residue is at least $2\pi/N$ away, larger than the error. Hence the q edges form a forest and require at least $q+1=n$ vertices. Mix the boundary record with a fraction in $(0,\epsilon_*/2]$ of the identity. These **positive definite** examples need n levels even with an additional error $\epsilon_*/2$. For n = 1 a single nonzero centered observable requires two levels.

Using disjoint powers of two for m independent scalar blocks gives a lower bound $m(n-1)+1$ for a common Hamiltonian. For $n\ge2$ write $q=n-1$ and $Q=mq$. Take
$$
 N=2^{Q+1},\quad D=(N/2)^{q-1},\quad
 \delta=1/(16QnDN),\quad \epsilon_*=(\delta/4)^{2q}/(16qD).
$$
Each block gets q of the Q distinct powers. Its polynomial bounds use q and the common separation $4/N$. The angular errors around a cycle add across **all** blocks. Now $Q\delta<2\pi/N$ as required. The block diagonal target mixes each block with the identity as above. The exact worst case for multiple probes is left open.

For one probe, the identity record and the [cold lower bound](VISIBILITY.md#the-finite-comparison-at-177-dates) give the stated $n+1$ worst case at visibility above one half. The threshold there uses the full span of the n dates. These are bounds on dimension for specified readings. Neither a horizon area nor a temperature is inferred from them.

Run `python3 -IBS joint.py` for exact finite checks of the spectral construction and controls. The continuous existence step is analytic. The result does not decide whether all measurements in a cosmological patch, with their products, operations and time dependence, have one entropy-sized realization.
