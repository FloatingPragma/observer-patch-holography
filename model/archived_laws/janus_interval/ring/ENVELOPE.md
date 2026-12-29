# How far do the comparisons have to reach?

The [two-exchange preparation](TWICE.md) fails on a finer chart. Here is a sufficient number of exchanges for any given spectral interval, and a lower bound with the same dependence on accuracy and gap in the polynomial class. Both concern the **symmetric second moments** of the Janus Interval ring and the proposed fixed gain. Janus is the reference candidate and the final law is open.

This is a calculation with a design target. It imports the desired quiet power to choose a preparation. It supplies neither an independent prediction of the target nor new delivered records.

[Construction](envelope.py) · [Independent checks](test_envelope.py)

## 1 · Substrate

Take the ordinary directed ring exchange $U$ and $H=(U+U^T)/2$. One application of $H$ averages the incoming and outgoing columns separately by $P$, using the [two local sums](TWICE.md). On a fresh directed sign list $s$ prepare $Q(H^2)s$ with rational polynomial $Q$ of degree at most $n-1$. Horner evaluation uses at most $2(n-1)$ applications of $H$ and stores the original sign and the current running value per direction. Each application needs both sides of the contact. This count excludes bit width, the exchanges needed to deliver the comparisons and a possible wait before the first measurement.

The covariance $Q(H^2)^2$ commutes with $U$. On the incoming measurements of a mode with cosine $\beta$ the power relative to unit directed variance is $g(z)=Q(z)^2$, $z=\beta^2$. The later single intervention is unchanged. Assume a certified lower bound $d$ on $\sqrt{1-z}$ for all measured nonconstant modes. Take $0<d<1$ and write $b=1-d^2$.

## 2a · Observer measurements and effective fields

Require the [ratio](PRIME.md) $R=2\sqrt{1-z}\,g(z)$ to be between one and $1+\epsilon$ throughout $[0,b]$. The one-sided condition is essential for positivity at the proposed gain. It suffices to approximate

$$
F(z)=[4(1-z)]^{-1/4}
$$

from above. No field value or observed variance goes into a coefficient.

### A finite upper bound

Choose $n$ distinct nodes strictly inside the interval. Let $W$ be their monic product, $p$ the degree at most $n-1$ interpolation of $F$, and $\rho$ an upper bound less than one for $\max_{[0,b]}|W|/W(1)$. Then

$$
(1-\rho) F(z)\le p(z)\le(1+\rho) F(z).
$$

To see this, interpolate $1/(1+t-z)$ at the same nodes for each $t\ge0$. The relative error is exactly $W(z)/W(1+t)$, since it vanishes at the nodes and is one at $1+t$. The denominator is at least $W(1)$. Integrate against $t^{-1/4}\,dt$. The integral converges and is a positive constant times $F(z)$ by scaling $t$ by $1-z$. Interpolation is a finite linear combination and hence commutes with this integral.

The roots of $T_n(2z/b-1)$, with $T_n(\cos x)=\cos(nx)$, give

$$
\rho_0=\frac1{T_n(2/b-1)}
=\frac1{\cosh(n\log((1+d)/(1-d)))} .
$$

The [implementation](envelope.py) keeps the certificate rational for rational $d$. Move each root slightly to a node $1-1/(4v^4)$ with dyadic $v$ approaching the desired value. The amplitude at the moved node is exactly $v$. Bound $\max|W|$ by the reciprocal leading coefficient of the shifted Chebyshev polynomial plus the sum of absolute coefficient differences between the two monic products weighted by $b^k$. Divide by $W(1)$. Refining the nodes eventually gives $\rho<1$ and $\rho\le1.01\rho_0$ by continuity.

Divide $p$ by $1-\rho$ and round every coefficient upwards to a multiple of $1/L$, with $L$ a power of two and $L\rho\ge16n$. Since $0\le z\le1$ and $1/F\le\sqrt2<3/2$, the resulting $Q$ satisfies

$$
1\le 2\sqrt{1-z}\,Q(z)^2
\le \left(\frac{1+\rho}{1-\rho}+\frac{3n}{2L}\right)^2 .
$$

The [tests](test_envelope.py) count roots of the two squared inequalities directly on the finished dyadic polynomials for two intervals and four lengths each. They also compare directed Horner evaluation with a separate averaging calculation on the two small charts.

| Lower bound on sine | Nodes | Applications of $H$ | Certified maximum excess below |
| ---: | ---: | ---: | ---: |
| 1/2 | 4 | 6 | 10.69% |
| 1/2 | 7 | 12 | 0.383% |
| 1/4 | 16 | 30 | 0.236% |
| 1/8 | 32 | 62 | 0.267% |

### A lower bound in the polynomial class

Suppose any nonnegative power $g$ of degree $m$ passes the same interval test. Then $4(1-z)g^2-1$ has degree at most $2m+1$, equals $-1$ at $z=1$ and is bounded in magnitude by $\epsilon(2+\epsilon)$ on the interval. Consequently

$$
\epsilon(2+\epsilon)\, T_{2m+1}(2/b-1)\ge1.
$$

Otherwise scale the shifted Chebyshev polynomial to agree at one. Its alternating extrema would exceed the error polynomial in magnitude, forcing at least $2m+1$ zeros of their difference inside the interval and a further zero at one. This is impossible by degree. For the directed construction $m\le2(n-1)$. Both estimates give a node count of order $d^{-1}\log(1/\epsilon)$ as $d$ and $\epsilon$ decrease. The lower bound is for uniform approximation. A discrete spectrum alone need not impose it.

## 2b · Shared predictions

On both small charts the [earlier exact test](ORDER.md) allows $d=1/2$. Twelve applications would certify less than 0.383 percent excess at this gain. Even on eighty homes only four applications fit before the terminal measurement with the two-relay protocol. A seven-node polynomial is therefore a resource estimate. It is not a reading from those books.

More generally the interval must be justified by the contact measurements or by an explicit chart assumption. The [refinement calculation](TWICE.md) forces $d$ to decrease at least as fast as a constant divided by $K$ when all modes matter.

An observer with the contact graph can choose a conservative interval without diagonalizing it. Let $V$ be the sum of degrees and $L_0$ the graph diameter. If a centred function has range $r$, its degree weighted squared norm is at most $Vr^2/4$ by comparison with the midpoint. A path between its two extremes contributes at least $r^2/L_0$ to the sum of squared edge differences. Hence $1-\beta\ge4/(VL_0)$ for every nonconstant mode. The triangular faces also give $\beta\ge-1/2$ by summing the nonnegative square of the three vertex values added together on each triangle. Thus $d^2\le\min(3/4,4/(VL_0))$ suffices. This choice can overestimate the required depth substantially.

The original preparation still uses finitely many signs. The fourth cumulant and measurement order problems in the [memory test](MEMORY.md) remain. A physically justified duration per exchange, the operational meaning of the gain and any reconstruction of depth or gravity remain open.
