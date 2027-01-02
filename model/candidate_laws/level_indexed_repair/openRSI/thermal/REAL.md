# Exact dimension for real thermal correlations on a time grid

**[Thermal covariance](README.md) · finite scalar result.** At $n\ge3$ equally spaced dates, the worst case over all real positive semidefinite Toeplitz matrices with unit diagonal has minimum Hilbert dimension
$$
 \boxed{\lfloor n/2\rfloor+2.}
$$
This remains the worst case even if the target must be positive definite. We give an explicit family of hard records and a positive tolerance on every entry.

Fix $0<\beta<\infty$, $\hbar>0$ and a sample spacing $\Delta>0$. The same values apply to every fit. A model consists of a finite Hamiltonian H and one Hermitian observable A with
$$
 \rho=e^{-\beta H}/\operatorname{tr}(e^{-\beta H}),\qquad
 \operatorname{tr}(\rho A)=0,\qquad \operatorname{tr}(\rho A^2)=1.
$$
Normalizing any positive variance gives this convention. Use the **unsymmetrized** readings
$$
 c_k=\operatorname{tr}(\rho A(k\Delta)A),\qquad
 A(t)=e^{iHt/\hbar}Ae^{-iHt/\hbar},\qquad
 T_{ij}=c_{i-j}\quad(0\le i,j<n).
$$
A real target requires zero imaginary parts at the sampled lags. There is no cap on energy range or observable norm. The construction depends on being free to choose the gaps and matrix elements. It predicts no prescribed interpolation between the dates.

## Which phases a thermal pair supplies

Order an energy basis by increasing $E_a$ and write $p_a$ for its Gibbs weights. Then $c_k=\int z^k\,d\mu(z)$ for the probability measure with mass $p_a|A_{ab}|^2$ at
$$
 z=\exp(-i(E_b-E_a)\Delta/\hbar)
$$
for every ordered pair. A transition from a lower to a higher level with gap G contributes at z, and its reverse at $\bar z$. The forward weight is larger. Their difference divided by their sum is $\tanh(\beta G/2)$. At a nonreal conjugate pair of phases with equal total masses, **both orientations of a positive energy gap** must therefore occur. At $z=-1$ the two contributions already coincide.

## The upper bound

Let $r=\operatorname{rank} T$. Take real Gram vectors $v_0,\ldots,v_{n-1}$ spanning $\mathbb R^r$. By the Toeplitz property the shift $v_j\mapsto v_{j+1}$ for $0\le j<n-1$ preserves the Gram matrix, so it defines an isometry of the corresponding spans. Complete orthonormal bases to extend it to a real orthogonal U. If $r=n$, either sign on the last direction is available. Choose $\det U=+1$.

The spectral measure of U at $v_0$ has the required moments because $U^jv_0=v_j$ for all the sample indices. It has conjugate pairs with equal weights, and possibly the two real phases. The orbit spans the space, so every eigenvalue is simple over the complex numbers. Write $l$ for the number of nonreal pairs, and $a,b\in\{0,1\}$ for presence of $+1,-1$. We have
$$
 2l+a+b=r,\qquad l+b\le\lfloor n/2\rfloor.
$$
Indeed for $r<n$ the latter follows from $r+1\le n$. For $r=n$ the determinant choice forces $b=0$.

Use dimensionless energies $E\Delta/\hbar$. Take two levels at $0,2\pi$, one level at $\theta$ for each pair $e^{\pm i\theta}$ with $0<\theta<\pi$, and a level at $\pi$ if needed. This uses $2+l+b$ levels. Use their actual normalized Gibbs weights $p_u$ indexed by these dimensionless energies.

* For weight w at **each** phase of a pair, choose real symmetric entries with squared magnitudes
  $$
  |A_{0,\theta}|^2=\frac{w(p_\theta-p_{2\pi})}{p_\theta(p_0-p_{2\pi})},
  \qquad
  |A_{\theta,2\pi}|^2=\frac{w(p_0-p_\theta)}{p_\theta(p_0-p_{2\pi})}.
  $$
  They are positive. The lower-to-higher transitions advance by $\theta$ and $2\pi-\theta$ respectively. Substitution gives w at each residue.
* For weight w at $-1$ take $|A_{0,\pi}|^2=w/(p_0+p_\pi)$ with its conjugate entry.
* For weight w at $+1$ use the two diagonal values $u/p_0,-u/p_{2\pi}$, where $u^2=w/(1/p_0+1/p_{2\pi})$. Their mean vanishes and their weighted second moment is w.

All other entries vanish. Each chosen element contributes independently in the energy-basis formula, which proves the upper bound.

## Records requiring the full dimension

Set $m=\lfloor n/2\rfloor$, $h=\lfloor(n-1)/2\rfloor$, $q=n-1$ and $M=2\cdot3^h$. Take equal weights $1/q$ on the q phases
$$
 \Xi=\{e^{\pm2\pi i3^j/M}:0\le j<h\}
 \ \cup\ \{-1\ \text{if n is even}\}.
$$
For example the lags starting at zero for $n=3,4$ are respectively $(1,1/2,-1/2)$ and $(1,0,0,-1)$. Their minimum dimensions are 3 and 4.

The matrix is positive semidefinite of rank q by the Vandermonde determinant. Its representing measure is unique. With $Q(z)=\prod_{\xi\in\Xi}(z-\xi)$ the known lags through $\pm q$ determine $\int|Q|^2=0$. All mass must lie on the indicated nodes, and the Vandermonde system fixes the weights.

In the graph of energy levels take one edge for each of the h nonreal pairs, and one edge for $-1$ if present. Each edge denotes an unordered pair of levels with a nonzero matrix element. Orient it by increasing energy. This gives m distinct edges. Traversal of any cycle adds the signed phase angles to zero modulo $2\pi$.

No cycle is possible here. Even allowing one additional edge of a repeated nonreal pair, each power $3^j$ has coefficient of magnitude at most two in the residue sum. Their combined absolute sum is at most $3^h-1<M/2$, so a single $M/2$ cannot cancel. Without it the largest power with a nonzero coefficient dominates all smaller ones. Thus every coefficient must vanish. In particular a label occurring only once on a cycle prevents cancellation.

The m chosen edges form a forest. In dimension at most $m+1$ they must be a spanning tree. Since $h\ge1$, choose a second edge realizing the opposite orientation of one nonreal pair. It must be a different unordered edge. At $n=3$ the two vertices are already joined. Otherwise, adding an unused edge to a tree creates a simple cycle of length at least three, with at least one label used just once, a contradiction. This proves the lower bound.

**Control.** The choice of phases matters. For four dates change the three nodes to $i,-i,-1$, still with equal weights. Three levels at dimensionless energies $0,\pi/2,3\pi/2$ suffice. The two transitions from zero have opposite residues. Choose their squared entries inversely proportional to the respective Gibbs weight differences, making the two imbalances cancel. Scale them together to put mass $1/3$ at each of $i,-i$. Use the transition between the upper levels for $-1$. Here two copies of $\pi/2$ add to $\pi$, so the triangle is possible.

## Stability under small errors

Let $s=\beta\hbar/\Delta$, $\gamma=s/(M+s)$ and $D=(M/2)^{q-1}$. One explicit tolerance is
$$
 \delta=\min\left\{\frac1{M(m+1)},\frac{\gamma}{16q^2 D}\right\},
 \qquad
 \epsilon_* = \frac{\gamma}{64qD}\left(\frac{\delta}{4}\right)^{2q}.
$$
Suppose each lag differs from the hard record by at most $\epsilon_*$ in complex modulus. Every thermal fit to those lags still needs at least $m+2$ levels. The following estimates use the sum of absolute polynomial coefficients as $\|\cdot\|_1$.

1. Take disjoint angular arcs of radius $\delta$ about the target nodes. Outside them every factor in Q has modulus at least $2\sin(\delta/2)\ge\delta/2$. Since $\|Q\|_1\le2^q$, the error in its squared norm integral is at most $4^q\epsilon_*$. The outside mass is therefore at most $B=\epsilon_*(4/\delta)^{2q}=\gamma/(64qD)$.
2. The Lagrange polynomial for each node has coefficient norm at most D, since chord separations are at least $2\sin(\pi/M)\ge4/M$. Its integral differs from $1/q$ by at most $D\epsilon_*$. On each arc its value differs from its value at the centre by at most $D(q-1)\delta$, by bounding the powers separately. Off the arcs its modulus is at most D. Thus each arc mass differs from $1/q$ by at most $D(\epsilon_*+(q-1)\delta+B)<\eta=\gamma/(4q)$.
3. Each nonreal pair of arcs still requires positive gaps of both orientations. The phase distance from 1 in angle is at least $\pi/M$, so the fractional thermal imbalance is at least $\tanh(\pi s/(2M))\ge\gamma$, using $\tanh x\ge x/(1+x)$ for $x\ge0$. A single orientation would give mass difference at least $2\gamma(1/q-\eta)>2\eta$. Any arc at $-1$ also has positive mass and excludes the zero gap.
4. In dimension at most $m+1$ a simple cycle would accumulate at most $(m+1)\delta<2\pi/M$ of angular error. Any nonzero residue of the centre angles is at least $2\pi/M$ away from zero modulo a turn. The forest contradiction therefore persists.

Mixing the hard matrix with any fraction in $(0,\epsilon_*]$ of the identity gives a real positive definite unit-diagonal Toeplitz matrix within this tolerance. The tolerance is conservative. It is uniform over candidate Hamiltonians and observables at the fixed scale s.

Run `python3 -IBS real.py` in this directory for [exact finite checks](real.py) of the thermal weights, modular obstruction, tolerance arithmetic and small examples.
