# One minimum work value for coherent weak doublets

Fix the charged inventory, the occupied sites and the exterior field reference. The
receivers compare the mean work on matched copies before and after a coherent
probe. **With the controls below, every local minimum has the same work value.**
Several preparations may tie there. Higher stationary lines admit arbitrarily
small changes that lower the mean, even when the probe must preserve the weak
doublet.

The first proof uses a phase conditioned on several exchange flags. The
[corollary](#individual-pair-pulses-suffice) needs only individual exchange
phases on a connected set of pairs.

## The records and the controls

Use $2k+1$ distinguishable weak sites with $k$ neutral uppers and $k+1$ negative
lowers. Hold $3k$ positive colours fixed on the same cut, so it reads $-e$.
The [five-site comparison](DESIGN.md#fixed-comparisons) tests the individual
pulses at $k=2$. Label a word by its set $S$ of upper sites. Start with one calibrated
field and route every exchange on one enrolled tree. A path transposition swaps
the two endpoints and restores the relays. By the [signed seam rule](../../SPEC.md#electric-seams),
the flux change on each tree edge equals the charge change on its chosen side.
Thus the final word fixes all the signed writes. In this common frame the full
exchange $S_{ij}$ simply permutes the site names in $S$.

On separate copies, the endpoints compare reciprocal electric readings and the
odd outcome of exchange against idle. For fixed real gains $J_{ij}$ the work
they infer is

$$
W(u)=\langle u,H u\rangle,\qquad
H=\operatorname{diag}_S\Big(\sum_s E_s(S)^2/36\Big)
  +\sum_{i<j} J_{ij}(I-S_{ij})/2 .
$$

Here $E_s$ is in thirds of $e$ and each link counts once. The second term uses
the measured odd probabilities. The comparison allows any finite sequence of
the following **booked** pulses. Pair up all sites except one. Compute the
exchange flags coherently for the disjoint pairs, apply a phase $e^{it}$ if
every flag is odd and undo the flag computations. Arbitrarily small angles of
either sign are available. The field step is parked, the paths leave no record
of which alternative ran and no outcome is discarded. These are apparatus
assumptions. Smallness refers to the change of the normalized preparation at
each completed pulse, up to common phase. The routes inside a pulse can make
large changes and the controller can exchange work.

## What the pulses can change

Write $L$ for the sum of the operations that lower one upper. The pure weak
doublets at this charge form $D=\ker L$. Each exchange preserves $D$. For a
pairing $b$ the product of the odd projectors is $P_b=|b\rangle\langle b|$.
Indeed each pair must carry the normalized antisymmetric upper–lower combination
of a strict birth, leaving the unpaired site lower. Thus $b\in D$ and the pulse
is exactly $\exp(itP_b)$. For $k=0$ there is just one word.

The pairings span $D$. To see this, the projector on their span commutes with
all site permutations. Its entries depend only on $|S\cap T|$, since this
number fixes the orbit of an ordered pair of words. Every such matrix is a
linear combination of

$$
B_j(S,T)=\binom{|S\cap T|}{j}=(M_j^\dagger M_j)_{ST},
\qquad M_j(A,S)={\bf1}_{A\subseteq S},\quad |A|=j,\quad 0\le j\le k .
$$

The binomial values form a triangular table with unit diagonal. For $j<k$,
lowering $k-j$ times gives $(k-j)!\,M_j$, which annihilates $D$. Since
$B_k=I$, the projector acts as a scalar on $D$. It fixes a pairing, so the
scalar is one.

Any two real pairings $b,c$ have nonzero overlap $s$. Superpose their edges,
counting a repeated edge twice. Alternating upper and lower along the path
between the unpaired sites is forced by the two lower endpoints. A shared
unpaired site is a path of length zero. Each even cycle has two choices with
the same relative sign, since reversing every letter flips an even number of
pair signs. With $r$ cycles, $|s|=2^{r-k}$.

Put $X_b=iP_b$. Direct multiplication gives

$$
[X_b,X_c]=s(|c\rangle\langle b|-|b\rangle\langle c|),\qquad
[X_b,[X_b,X_c]]=-is(|b\rangle\langle c|+|c\rangle\langle b|-2sP_b).
$$

Taking a real basis from the pairings shows that these brackets and the
$X_b$ span all skew-Hermitian operators on $D$. For each such $K$ a finite
pulse sequence gives $I+tK+o(t)$ as $t\downarrow0$. Indeed, multiplying the
four factors $e^{aX}e^{aY}e^{-aX}e^{-aY}$ gives $I+a^2[X,Y]+O(a^3)$.
Commuting this product with a further pulse gives the nested bracket at
order $a^3$ with error $O(a^4)$. Use square or cube roots of the desired
coefficient times $t$, invert for negative signs and concatenate. Every
completed pulse approaches identity.

## The descent

Let $A$ be the compression of $H$ to $D$. This computes the same mean on
$D$ even when the electric term couples it to other weak sectors. For a unit
input $u$ and any $v\perp u$ in $D$, take
$K=|v\rangle\langle u|-|u\rangle\langle v|$. The output is
$u_t=u+tv+o(t)$. Unless $Au=W(u)u$, choosing $v=W(u)u-Au$ lowers the
mean to first order by $2t\|v\|^2+o(t)$. At an eigenvector with a lower
unit eigenvector $v$, normalization gives exactly

$$
W(u_t)-W(u)=\langle u_t-u,(A-W(u)I)(u_t-u)\rangle
           =t^2(W(v)-W(u))+o(t^2)<0
$$

for sufficiently small positive $t$. Only the lowest eigenvalue can be a
local minimum. An arbitrarily small decrease need not be resolved in a
finite sample.

## Individual pair pulses suffice

**Corollary.** Allow only the pulses $\exp(itP_{ij})$ with
$P_{ij}=(I-S_{ij})/2$ on a connected graph of weak sites in the same tree
frame. The same descent holds. No phase conditioned on several flags is
required. The gains in the work meter can be different from those used to
perturb the preparation.

We prove the needed control statement by induction. For $n$ sites and $r$
uppers, $0\le 2r\le n$, write $D_{n,r}=\ker L$ on the words of that size.
The original comparison uses $n=2k+1,r=k$. Other counts are auxiliary vector
spaces in the proof. The incidence argument above applies unchanged, so every
operator commuting with the permutations on $D_{n,r}$ is scalar (extend it
by zero on the orthogonal complement). In particular there is no proper
nonzero invariant subspace.

**Dimensions and ranks.** Let $U=L^\dagger$ add one upper. On words of size
$r$, $LU-UL=(n-2r)I$ by cancellation of the off-diagonal entries. Thus $U$
is injective below half filling, since
$\|Ux\|^2=\|Lx\|^2+(n-2r)\|x\|^2$. Applying this at size $r-1$ shows
that $L$ from size $r$ onto size $r-1$ is surjective for $r>0$.
With out-of-range binomial coefficients zero,

$$
d(n,r)=\dim D_{n,r}=\binom nr-\binom n{r-1},\qquad
p(n,r)=\frac{\operatorname{rank}(P_{ij}|_{D_{n,r}})}{d(n,r)}
=\frac{r(n+1-r)}{n(n-1)} \quad (n\ge2).
$$

Indeed, for $r>0$ the odd pair consumes one upper and is killed by lowering,
so the rank is $d(n-2,r-1)$. For $r=0$ the rank is zero.

**Induction step.** Take the real Lie algebra generated by $iP_{ij}$, that is,
the real span of these matrices and all their iterated commutators. It contains
the generator for every pair. For $P=P_{ij}$ and any matrix $X$ in the algebra,
$S_{ij}XS_{ij}=X+2[iP,[iP,X]]$, and edge transpositions on a connected graph
generate every permutation by path swaps. This argument uses only brackets.
It requires no full swap as a perturbing pulse.

We show that the complex span contains every traceless matrix on $D_{n,r}$.
This is automatic in dimension one. For $r>0$ split off the last site and
put $m=n-1$. The two orthogonal blocks for the first $m$ sites are
$D_{m,r}$ and $D_{m,r-1}$. In fact, writing a vector as $(x,y)$ according
as the last site is lower or upper gives $Lx=-y$, $Ly=0$ on the first $m$
sites. One solution for $x$ is $-Uy/(m-2r+2)$, orthogonal to $\ker L$.
If $2r=n$, the first block is zero by the equal dimensions of the two middle
word spaces on $m$ sites and surjectivity of $L$. In that case induction on
the second block suffices.

Suppose both blocks occur. In the complex algebra of the first $m$ sites take
the span of its commutators. It projects onto all traceless matrices in each
block by induction, since off-diagonal matrix units and diagonal differences
are commutators of traceless matrices. The next step proves that the two
blocks can be controlled independently.

* The traceless matrices in dimension $d>1$ are simple under brackets.
  Indeed, a nonzero ideal contains an off-diagonal matrix unit. Bracket a
  nonzero diagonal element with a suitable unit if needed, then isolate one
  off-diagonal entry by polynomial interpolation in the bracket with a
  traceless diagonal having distinct ordered differences (powers of two
  minus their mean). Bracketing with the reverse unit gives a diagonal
  difference, and further brackets with matrix units give every other unit
  off the diagonal and all diagonal differences.
* A block of size one has zero traceless algebra and needs no separation.
  In higher dimensions the elements supported on just one block project to
  an ideal in its traceless algebra, hence give either that whole algebra
  or zero. In the former case subtracting these elements isolates the
  other block too. If neither block can be isolated, both projections are
  isomorphisms, so both sizes equal some $d>1$.
* In the equal-size case bracketing with the same first-pair projector would
  have the same rank on both projections, since it preserves the commutator
  algebra. A projector of rank $q$ acts by bracket with rank $2q(d-q)$,
  counting the two off-diagonal rectangles in its eigenbasis. But
  $p(m,r-1)<p(m,r)\le1/2$ by the formula above for $m\ge3$. The ranks
  differ. For $m=2$ both blocks have size one.

The sum of the first $m$ sites' pair projectors acts as a scalar on each
block by permutation invariance. The scalars $\binom m2 p(m,j)$ differ for
$j=r,r-1$. Some pair involving the last site must connect the blocks by
irreducibility. Bracketing that projector once and twice with the sum
isolates its two opposite off-diagonal rectangles by linear combination.
Neither is zero by Hermiticity. Brackets with the independent traceless
blocks multiply a rectangle on the left or right. Together with the identity
operation these multipliers span all matrices on each side, so every
rectangular unit is obtained. Opposite units give the missing diagonal
differences. This proves the induction.

The real span of commutators consists of traceless skew-Hermitian matrices.
Its complex span contains every traceless matrix, so its real dimension
is at least $d(n,r)^2-1$, the full dimension of that skew-Hermitian space.
In particular it contains the $K$ used in the descent. The pulse loop
argument extends to every finite bracket depth. Commuting two products with
leading terms $a^j X,a^\ell Y$ beyond identity gives leading term
$a^{j+\ell}[X,Y]$, by subtracting their products in opposite orders and
multiplying by the inverses. Thus the single-pair pulses also give
$I+tK+o(t)$ with every partial product tending to identity.

## Scope

This result concerns the measured mean under the stated interventions.
It gives no free transition, decay rate or barrier bound for more restricted
motions. Distinct conserved inventories, disconnected supports, independent
circulating fluxes and other superselection sectors require separate
comparisons. A minimum of a dispersion within an independently identified
family is a different test.
