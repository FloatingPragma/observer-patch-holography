# How much reversible memory does one comparison require?

**2a and 2b · [PC-008733](https://openrsi.foundation/openrsi-physics/commons/p/PC-008733/) · A conditional clock test for OW-03.** P and H can recover all 25 early counts from [two stopping positions](COUNTER.md) by contact 62. At the first opening a single prescribed bit at P, the presence of F at intake 51, already distinguishes zero from every positive count tested. A repeated closed quantum operation representing each unit faces very different constraints depending on what must be retained. At fixed nonzero error, the smallest dimension grows logarithmically in the number of possible counts for the bit alone, **linearly** for the joint reading.

The command is an external deposit at Y. The law assigns no elapsed time to it. We test a proposed description using one fixed unitary $U$ per unit, common input $\rho$ and one fixed final instrument. Charge every memory used between units to the dimension. No counter, preparation label, changing instrument, shared random program selecting $U$ or other side information is free. Only the reported answers at the end are required. A driven operation with fresh dissipative memory can implement the bit with an absorbing second state. These bounds neither impose unitary dynamics on the payment rule nor count the microstates of a de Sitter horizon.

## A finite decision with and without errors

Take counts $j=0,\ldots,n-1$ and dimension $d$. The best possible probability of decoding the count correctly **on the worst input** is exactly $\min(1,d/n)$. For effects $F_j$ the sum of the successes is at most $\sum_j\operatorname{tr}F_j=d$. For $d\le n$ choose any $d$ different $n$th roots as eigenvalues and a unit vector $\psi$ with equal probabilities on them. Use

$$
 \psi_j=U^j\psi,\qquad F_j=(d/n)|\psi_j\rangle\langle\psi_j|.
$$

The finite geometric sum gives identity and each success is $d/n$. Append unused dimensions when needed. After decoding, output the corresponding deterministic P and H strips. Thus at two percent error the observed joint test still takes 25 dimensions. At four percent it takes 24.

**What equality forces.** At success $d/n$ for $d\le n$, every trace bound must be tight. Each $F_j$ is supported on eigenvalue one of its input, forcing a pure input. The effects are exactly as displayed. In an eigenbasis of $U$, completeness forces equal weights $1/d$ and makes every pair of different populated eigenvalues have ratio a nonidentity $n$th root. Repeated eigenvalues are excluded by the same off-diagonal equation. The grid is unique up to a common rotation and choice of subset. For $d=n$ the next count necessarily returns to the original answer. With the first 24 counts alone a 24-dimensional perfectly fitted predictor would therefore predict a miss at 51 for count 24. Both archived placements give a hit. A 25-dimensional exact model predicts the same miss at count 25. The extended payment recurrence gives a hit. Count 25 is a deduction on a larger reserve, outside the archive.

This describes a *predictor* at equality. A [visibility test](../../../openRSI/clock/VISIBILITY.md) on coherent superpositions of these levels would need an independent preparation and interferometer. The measured sequence of certain answers does not supply either.

## If only the bit at 51 matters

For no error, a purification $\psi$ has $\langle\psi,U^j\psi\rangle=0$ for $1\le j<n$, with the unitary acting trivially on the purifying system. The first $n$ translates are mutually orthogonal. This is the [earlier spectral bound](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/turn/mark_bill/transfer/fixed/leaf/repeat/README.md). The clock spectrum on the input needs at least $n$ distinct phases, regardless of extra multiplicity. If exactly $n$ are occupied, the Fourier matrix argument on their span forces the complete regular grid again.

For error $\epsilon\in(0,1/2)$, take any integer $m>4$ with $\sin(2\pi/m)<1-2\epsilon$. If $n>m^{d-1}$, bin the $d-1$ eigenangles relative to the first into $m$ equal arcs each, for the first $n$ powers of $U$. Two powers share all bins. At their positive difference the eigenvalues lie within $2\pi/m$ of a common phase. The real part of the rephased overlap is at least $\cos(2\pi/m)$, so no event can change probability by more than $\sin(2\pi/m)$. The bit needs a change of at least $1-2\epsilon$. Thus $d\ge1+\log_m n$.

Conversely fix $d$ independent uniform angles once, take equal weights and ask only for return to the initial ray. For each nonzero count the overlap is an average of independent uniform complex phases. Applying Hoeffding to both quadratures gives probability at most $4\exp(-d\epsilon/4)$ of a squared overlap above $\epsilon$. A union bound proves existence when $d>4\log(4(n-1))/\epsilon$. The angles are fixed for all trials. There is no run-by-run randomization. This gap in memory costs is a reason to specify the whole comparison before interpreting a clock fit.

## A lower bound on action, if time is supplied

Now assume $U$ comes from an autonomous Hamiltonian bounded below for an independently measured common duration $\Delta$ per unit. Set $X=\Delta(H-E_0)/h\ge0$ with Planck constant $h$. Use its distribution on the input. Write $x=X\bmod 1$ and denote this phase distribution by $\mu$. For either perfect test

$$
 \mathbb E X\ge \frac{n-1}{2n}.
$$

To prove this, interpolate $x$ by a real trigonometric polynomial $P$ of degree $n-1$ on $0,1/n,\ldots,(n-1)/n$, also matching slope one at the nonzero nodes. These $2n-1$ conditions are independent because their homogeneous version forces more than $2n-2$ zeros counting multiplicities. The error $x-P(x)$ has the specified zeros and its derivative has at least $2n-2$ by Rolle's theorem. This exhausts the derivative's zeros, so each interior node is double, there are no other zeros, and the sign is positive from the value one at the right endpoint. Since the first $n-1$ Fourier moments vanish, the expectation of $P$ equals its average on the grid. This proves the bound. Equality requires the complete grid, equal weights and no extra integer turns. For 25 counts the lower bound is $12/25$. No relation between this quantity and a purchase bill has been assumed.

## A common predictor for arbitrarily long counts

The previous experiments have finite funding. The following comparison additionally requires **the same** input and unitary to work as the reserve and observation horizon grow. For exact counts on all horizons, all positive Fourier moments vanish. The phase distribution must be uniform by trigonometric approximation. Thus a fixed pure point spectrum fails, including a countably infinite one. Minimum mean action $1/2$ uses a uniform band $0\le X<1$. Its overlap at a fraction $z$ of the unit duration has magnitude $|\sin(\pi z)/(\pi z)|$. Extra integer turns preserve the count data and can change this interpolation.

There is a sharp noisy version for the full count. Write $f(x)\,dx$ for the absolutely continuous part of $\mu$. Given the phase distribution, the best uniform success over all horizons, allowing a pure realization, is

$$
 p_*=\left(\int_0^1\sqrt{f(x)}\,dx\right)^2 .
$$

**Upper bound.** Purify and dilate the measurement. At count $j$ normalize the projection of the translated vector onto the correct output. These normalized vectors are orthonormal and their overlaps with the corresponding inputs are the square roots of the individual successes. If every success is at least $p>0$, summing and using the trace norm of the matrix of input columns gives $n\sqrt p\le\operatorname{tr}\sqrt{G_n}$ for their Gram matrix. Evaluate the trace in a discrete Fourier basis with arbitrary common frequency offset. Concavity of the square root bounds each diagonal entry by the square root of the corresponding diagonal of $G_n$. With a choice of Fourier sign those diagonals are samples of the convolution $\mu*F_n$, where

$$
 F_n(x)=\frac1n\left|\sum_{j=0}^{n-1} e^{2\pi i jx}\right|^2 .
$$

Averaging over the offset gives $\sqrt p\le\int\sqrt{\mu*F_n}$. These convolutions tend to $f$ almost everywhere. Indeed the kernel is bounded by $\min(n,1/(4n\,\mathrm{dist}(x,\mathbb Z)^2))$. At differentiation points, split into the interval of radius $1/n$ and doubled annuli. The variation of $\mu-f(x)\,dx$ in radius $r$ is $o(r)$, so the nearby terms are bounded by an arbitrarily small constant times a summable geometric series. The remote tail vanishes. The square roots have unit squared integral, hence uniformly small integral on sets of small measure. This proves the upper bound, even with a different instrument at every horizon.

**Attainment.** In $L^2[0,1]$ take the input $\sqrt f$, with any missing norm in a separate singular sector realizing the remaining measure. Let $U$ multiply by $e^{-2\pi i x}$. Read the Fourier basis of the first sector and treat all unused outcomes as failures. Every nonnegative count has the stated success.

Consequently the least mean action at a prescribed uniform success $0<p<1$ is

$$
 A(p)=a(a+1)\log(1+1/a)-a,\qquad
 p=a(a+1)\log^2(1+1/a),\quad a>0 .
$$

Indeed Cauchy gives $p\le(\mathbb E X+a)\log(1+1/a)$ for every $a>0$. The density $a(a+1)/(x+a)^2$ on the first band attains both bounds for the displayed $p$. The parametrization rises from zero to one since $(2a+1)\log(1+1/a)>2$ by strict convexity of the reciprocal and midpoint integration. At 98% success the required mean action exceeds 0.41. The [small check](dimension.py) verifies the finite readouts, sharp examples and numerical action estimates.

These bounds concern the capacity of a proposed quantum description on a named domain. The family needs increasing funding to expose arbitrarily many distinctions. A finite patch with a fixed accessible resource budget need not realize that family. This is why the comparison leaves the cosmological horizon question open.
