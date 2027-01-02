# Which joint records fit a finite thermal system?

**2a · [Physics Commons PC-008733](https://openrsi.foundation/openrsi-physics/commons/p/PC-008733/).** An observer samples m Hermitian probes on n equally spaced dates. Include both quadratures of every correlation, even between different probes. There is an **exact test** of whether one finite thermal model can return the whole table. Its answer is independent of the chosen positive temperature. Every positive definite stationary table passes. Only a singular positive stationary table can fail the null test. A fit alone is no evidence for a thermal source. With errors use the [bandwidth test](#necessity-and-a-finite-bandwidth-test) when an independent bound is available.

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

Count one level per Hilbert space dimension, including multiplicities of an energy. For rank $r>0$, at most $r+1$ levels suffice. In this construction **every** real linear combination A of the probes with nonzero variance can simultaneously obey
$$
 \frac{\operatorname{Tr}\rho A^2}{\|A\|^2}>v_0
$$
for any specified $0<v_0<1$. The zero table needs one level. If only test 3 fails, arbitrarily accurate fits still exist with the same $r+1$ bound and range guarantee.

Without the range requirement, $mn$ levels suffice for all exactly attainable tables when $mn\ge2$. For $n\ge2$ a [stronger bound](#sharing-the-constant-part-across-probes) is $m(n-1)+b$ where b is the smallest positive integer with $\binom b2\ge\lfloor m/2\rfloor$. This covers singular tables too. For independent scalar blocks the **exact worst case** is $m(n-1)+1$.

For one probe and $n\ge2$, the worst case among **positive definite** tables is exactly n. With $v_0=1/2$ it is exactly $n+1$ in the [cold regime](VISIBILITY.md#the-finite-comparison-at-177-dates), including n = 177 at $2\pi\beta\hbar/((n-1)\Delta)\ge28$ by the [improved estimate](CROSSOVER.md). These are sufficient cold conditions. These results allow complex correlations. The [real subproblem](REAL.md) has a smaller unrestricted worst case for $n\ge5$.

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
A nearly null combination can bound the product of inverse temperature and energy span. Converting this into a span in the observer's units requires an independent temperature. In the two-date example a fit within $\epsilon<1$ requires $R\ge(2-\epsilon)/\epsilon$. With fixed spacing, phase matching can impose further restrictions.

## Constructing a common Hamiltonian

Use inner products conjugate-linear in the first argument. Put $s=\beta\hbar/\Delta$.

**1. Build the shift.** Take Gram columns $v_{ja}$ for K in dimension r. The map $v_{ja}\mapsto v_{j+1,a}$ for $j<n-1$ preserves all inner products on its domain by test 2. It extends to a unitary U by matching orthonormal bases of the complements. Thus $v_{ja}=U^jv_{0a}$.

Make these choices continuous for nearby matrices M satisfying 1 and 2 with the same kernel. Use columns of $\sqrt M$ in the fixed range. Dependencies of every sublist are fixed. Choose a maximal independent list among the columns of the first $n-1$ dates and its shifted list. Orthonormalize in the same order. At K complete each list by fixed auxiliary vectors and keep those choices while orthonormalizing nearby. Independence is open. Empty lists for n = 1 cause no difficulty.

Choose a cut on the unit circle away from the spectrum at K. Write $U=\exp(iB)$ with eigenangles in a fixed interval of length $2\pi$ starting at a strictly positive angle. The cut remains in a gap nearby, so B is continuous by the chosen branch of the logarithm. Degeneracies need no continuous choice of eigenvectors.

**2. Suppress the reverse response.** Adjoin one ground level of energy zero. On the other r levels take dimensionless Hamiltonian $B+2\pi L I$ with positive integer L. Physical energies have the factor $\hbar/\Delta$. Write $p_0$ for the ground probability. Give $A_a$ just the column $v_{0a}/\sqrt{p_0}$ from the ground to the excited subspace and its adjoint. It is centered. At date j its Heisenberg column is $v_{ja}/\sqrt{p_0}$.

With V the matrix of columns $v_{ja}$ before scaling, the thermal table is
$$
 M+E_L(M),\qquad E_L(M)=e^{-2\pi Ls}\ \overline{V^* e^{-sB} V}.
$$
The ground row gives M. The other rows give precisely the conjugated reverse term. It is positive semidefinite, block Toeplitz and has norm at most $e^{-2\pi Ls}\|M\|$. Its kernel contains the conjugate of the kernel of M. This proves the approximation statement with $M=K$. For any real combination with column v, the squared operator norm is $\|v\|^2/p_0$ and the variance is at least $\|v\|^2$. Since $p_0\ge1/(1+r e^{-2\pi Ls})$, the simultaneous range assertion follows.

**3. Remove the error exactly.** Suppose test 3 holds. Work in the real vector space of Hermitian block Toeplitz matrices annihilating $\ker K$. A sufficiently small closed ball there about K is positive on its range and has the same kernel throughout. Every sublist of Gram columns keeps its rank because the kernel is fixed. Choose its operator norm radius below the least positive eigenvalue of K and within the continuity neighborhood of step 1. The reverse term belongs to this same space by test 3. For sufficiently large L the continuous map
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

Apply step 1 to P in a continuously varying basis of its range, obtained by orthonormalizing a fixed independent column sublist. The shift's domain has constant dimension by the preceding paragraph. Supply $a dd^*$ by adding to probe b a diagonal part $\sqrt a\,d_{0b}$ times the same centered diagonal operator of unit thermal variance. Use one value on the ground and a second on all the excited levels. This commutes with H. Cross terms with the other entries vanish because those entries connect only the ground and excited subspaces. The result is M plus the continuous, uniformly small reverse term of P. Apply step 3 in the **original** full space of Hermitian block Toeplitz matrices. No kernel condition on P is needed. There are $mn-1$ excited levels and one ground. The diagonal operator need not have small norm.

## Sharing the constant part across probes

Suppose $n\ge2$. For **all** m probes together the preceding $mn$ bound can be reduced to
$$
 d=m(n-1)+b,\qquad b=\min\{k\ge1:k(k-1)/2\ge\lfloor m/2\rfloor\}.
$$
For example four probes on two dates need at most seven dimensions, and eight on two dates at most twelve. The construction has no signal range guarantee. It allows very high energies separated by whole turns between samples. It works at every rank, including a drop in the rank of the imaginary part of a constant block.

**Remove all constant directions.** In the range of K take the subspace of columns constant across dates. It has a real orthonormal basis by test 3. Put the basis in the columns of F and denote their number by l. For each trial M on the same small ball as in step 3 set
$$
 G=(F^*M^+F)^{-1},\qquad P=M-FGF^*.
$$
Here $M^+$ is the inverse on the range and zero on the kernel. Omit the subtraction if $l=0$. The middle factor in $P=\sqrt M(I-\Pi)\sqrt M$ is the complement of the orthogonal projection onto the columns of $(M^+)^{1/2}F$. Thus P is positive, block Toeplitz and has rank $s=r-l$. Its range is contained in the range of M and contains no nonzero constant column. Indeed the columns of $M^+F$ are in its kernel and $F^*M^+F$ is invertible.

Take Gram columns $v_{ja}$ for P. The differences $v_{j+1,a}-v_{ja}$ span their s-dimensional space. A vector orthogonal to every difference would give a constant evaluation column in the range of P, hence zero. In particular $s\le m(n-1)$. These differences are images of the first $n-1$ dates under the shift minus the identity. The shift therefore already has full domain and is uniquely unitary. Fix an independent sublist of s columns from those dates at K. It stays independent on a small ball, giving a continuous frame and a continuous shift there. This argument needs no choice of basis for a varying null space. If $s=0$ skip the shift construction.

**Fit the varying part.** Use the ground and s excited levels of step 2 on P. Reserve b levels including that ground for the constant part. Add unused levels if needed to reach d. With the actual total ground probability in the normalization, the reverse contribution is exactly $E_L(P)$ as in step 2. It kills $\ker K$ because P kills that kernel and the kernel is closed under conjugation. It is continuous and uniformly small since $0\preceq P\preceq M$. Step 3 on the original face gives a trial M with $M+E_L(P)=K$. The extra levels change the ground probability but cancel out of the reverse term. At this point the varying part realizes $P+E_L(P)$.

**Fit G at this one trial.** Whiten its positive real part by a real congruence. A real orthogonal change of basis puts the resulting matrix into single ones and blocks
$$
 \begin{pmatrix}1&i\lambda\\-i\lambda&1\end{pmatrix},\qquad 0<\lambda<1.
$$
Indeed a real skew matrix splits into orthogonal rotation planes and a kernel. Positivity gives the strict upper bound. Choose the b reserved energies to be consecutive multiples of one large whole-turn energy $2\pi J\hbar/\Delta$, with J a positive integer. All transitions between them have phase one on the grid. Give each nonzero plane its own unordered pair, allowing shared endpoints. There are enough pairs since $l\le m$.

For a pair of thermal probabilities $p>q$, choose J large enough that $t=(p-q)/(p+q)>\lambda$ on every assigned pair. Put entries $a,ia$ from lower to higher energy in the two probes, with conjugates on return and $a^2=\lambda/(p-q)$. Their two variances are $\lambda/t$ and their cross entry is $i\lambda$. Supply the missing $1-\lambda/t$ on the two diagonals of the Gram block. All such real variances and single ones fit on mutually orthogonal centered diagonal observables since $d-1\ge m$. Undo both real changes of coordinates and take the combinations given by the rows of F. This gives $FGF^*$.

Distinct unordered pairs are orthogonal in the thermal inner product even when they share a level. None coincides with a varying transition, and the diagonal observables are orthogonal to all of them. Hence the whole table is K. Only the shift and reverse term had to vary continuously before the fixed point. No continuity of the rotation planes is needed.

**Independent scalar blocks.** If there are no cross correlations, restrict the trial ball to the block diagonal subspace and use a basis F supported on individual blocks. Then G is real diagonal, and the residual shift and reverse contribution split by probe. The previous construction needs just $b=1$ because no constant imaginary entries remain. This proves sufficiency of $m(n-1)+1$ even for singular attainable blocks. The next section gives examples attaining it.

## A sharp scalar lower bound with tolerance

Set $q=n-1$, $N=2^{q+1}$ and give each of the q nodes $z_j=\exp(2\pi i\,2^j/N)$, $0\le j<q$, weight $1/q$. Use moments $K_{ab}=\int z^{b-a}\,d\mu(z)$. This one-sided boundary record need not be thermal itself. Every sufficiently close normalized stationary fit must place weight near each node. Here are constants for entrywise complex error,
$$
 D=(N/2)^{q-1},\quad \delta=\frac{1}{16qnDN},\quad
 \epsilon_*=\frac1{16qD}\left(\frac{\delta}{4}\right)^{2q}.
$$
These constants certify existence. They are very conservative. For example $\epsilon_*<2\cdot10^{-39}$ at $n=4$. The angular arcs of radius $\delta$ are disjoint and avoid 1 and each other's inverses. Put $Q(z)=\prod_j(z-z_j)$. The moments through q determine the integral of $|Q|^2$ with error at most $4^q\epsilon_*$. Outside the arcs $|Q|\ge(\delta/2)^q$, so outside mass is at most $1/(16qD)$. The Lagrange polynomial of a node has coefficient absolute sum at most D since node separations are at least $4/N$. Its change on any arc from the centre is at most $D(q-1)\delta$. Comparing its integrals puts each arc mass within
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
Each block gets q of the Q distinct powers. Its polynomial bounds use q and the common separation $4/N$. The angular errors around a cycle add across **all** blocks. Now $Q\delta<2\pi/N$ as required. The block diagonal target mixes each block with the identity as above. This matches the independent block upper bound. For arbitrary cross correlations the worst case lies between $m(n-1)+1$ and $m(n-1)+b$ for $n\ge2$. The gap for $m>1$ remains open.

For one probe, the identity record and the [cold lower bound](VISIBILITY.md#the-finite-comparison-at-177-dates) give the stated $n+1$ worst case at visibility above one half. The threshold there uses the full span of the n dates. These are bounds on dimension for specified readings. Neither a horizon area nor a temperature is inferred from them.

Run `python3 -IBS joint.py` for exact finite checks of the spectral construction and controls. The continuous existence step is analytic. The result does not decide whether all measurements in a cosmological patch, with their products, operations and time dependence, have one entropy-sized realization.
