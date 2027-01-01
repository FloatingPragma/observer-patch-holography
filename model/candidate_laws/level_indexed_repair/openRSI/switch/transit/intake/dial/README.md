# Can the receipt dial run on its own?

**2a and 2b · bounded Level 202 · seed 1477 · q97.** At each intake close an observer can read its own receipt count modulo three. Suppose an independent clock has to run continuously and reproduce each reading when checked, without being told of the incoming payments. How much memory would it need, and which timing ambiguities would it resolve?

**On one purchase, the smallest clocks that fit the early readings need 222 and 231 dimensions at observers 0 and 5.** With sufficiently narrow frequency bands, the last three checks at 5 force a duration ratio of two at observer 110. The early minimum at 0 cannot pass its last checks at *any* admissible ratio in that band. Giving 0 a larger clock restores a joint fit. Allowing fast rotations also restores a joint fit, with different ratios. The frequency and dimension restrictions are tests on proposed calibrations.

[Exact replay](size.py) · [Proof of the sharp frequency thresholds](BAND.md) · [Short three-level test](HAND.md) · [Three observers compare one signal](EDGE.md)

## What is measured and what is supplied?

Use moved A from the [five purchases](../CLOCK.md) at both priorities of 27. The signed books fix the local order and receipt count at each intake close. The [paper's modular dial](../../../../../../../../paper/executable_observer_construction.tex#L804-L880) advances on every credit. Its supplied operation already gives the desired reading with three sectors.

Test a stronger proposal on a copy. At the first close in the table below, prepare any of three launch sectors $a=0,1,2$. Use one fixed autonomous unitary group and one fixed three-outcome measurement at this observer. At any listed close with receipt count $h$, require answer $a+h-h_{\rm first}\pmod 3$ with certainty. Take independent copies for the different stopping points. The clock receives no further signal, including no information about the stopping point. There is no restriction to a particular basis or a nondegenerate generator. Count the full Hilbert dimension available to the clock, including auxiliary memory. The measurement sees only the clock.

Each observer may have its own clock, origin and constant conversion of duration. Use the [repeatable directed delay hypothesis](../CLOCK.md#why-the-duration-answers-separate) on first-service payments between the 162 occupied readers. A sending close precedes the close receiving that payment by $d_{uv}>0$ in comparable units. Repeat that delay on the same directed contact within this purchase. Preserve strict order on every local entry and payment. This compares intervals and requires no global start or scheduler clock.

## Which dates do the payments fix?

Write $R=d_{0,5}+d_{5,0}$ and use it as a unit. Put $z=(d_{110,83}+d_{83,110})/R-1$. Observer 110 can test the same number by comparing two returns,
$$
\frac{[29,30]_{110}}{[21,22]_{110}}=1+z,\qquad [i,j]_u=\text{duration from close }u[i]\text{ to }u[j].
$$
The books give the **sharp range** $-1<z<3$. The two positive gaps $[35,36]_{56}$ and $[21,22]_{83}$ sum to $(3-z)R$. Along with the positive return of length $(1+z)R$ this proves the strict bounds. For sufficiency the [replay](size.py) verifies weak assignments at both endpoints with nonnegative prices and nondecreasing dates on every entry. It also checks the strict uniform assignment at zero. Interpolating each endpoint with zero supplies every interior value. No endpoint is admissible.

Measure each close relative to the first listed close of its own observer. Times in the prefix are integers in units of $R$. The three subsequent closes have the offsets shown. The full dates use one common $z$.

| Observer | Prefix credits | Number of closes | Last prefix date | Last three credits | Last three dates |
|---|---|---:|---:|---|---|
| 0 | 149 through 231 | 51 | 81 | 232,233,234 | $101+z,110+z,130+z$ |
| 5 | 155 through 257 | 53 | 80 | 258,259,260 | $110+z,124+z,129+z$ |

A close can advance the clock by several credits. To check the table, express dates along a spanning forest of the matched payments. Every extra edge supplies a homogeneous equation on the prices. The replay reduces each claimed date difference and both strict-bound identities to zero against these equations by integer elimination. This uses the purchase's books even for the early dates. The separation into early and late tests concerns the dial readings.

## Exact dimension from conflicting answers

Write $U$ for one $R$ of evolution, $v_a$ for the three launch vectors and $h_t$ for the credits accumulated by integer date $t$. For every positive integer difference $j$ present among the dates, collect the observed changes $h_{t+j}-h_t$ modulo three. Let $m$ be the first positive difference for which there are fewer than two changes.

For each $0<j<m$ and pair of starts $a,b$, choose a recorded difference giving $a+h_t\ne b+h_{t+j}\pmod3$. A measurement returning different answers with certainty has orthogonal input supports. Thus
$$
\langle v_a,U^j v_b\rangle=\langle U^t v_a,U^{t+j}v_b\rangle=0.
$$
The three starts are themselves orthogonal. Translating these equalities gives $3m$ orthonormal vectors $U^k v_a$ for $0\le k<m$. The argument also works for mixed launches by taking a unit vector in each support. One cannot reduce the bound by keeping a separate launch label at the reader under this measurement rule.

For a matching construction take basis vectors $(k,a)$ with $m$ positions and three sectors. Advance $k$ by one, adding $s$ to $a$ modulo three on every wrap. At position $k$ use a fixed offset in the measurement of $a$. A date $t=qm+k$ requires this offset to equal $h_t-qs\pmod3$. For every entry in the following table the offsets agree at repeated positions. A Hermitian logarithm of the permutation gives a continuous unitary group with frequency span below one turn per $R$. The same construction can carry superpositions by applying the offsets coherently before reading the sector.

| Observer | Prefix $(m,s)$ | Complete at $z=0$ | Complete at $z=1$ | Complete at $z=2$ |
|---|---|---|---|---|
| 0 | (74,0) | (92,0) | (80,1) | (80,1) |
| 5 | (77,0) | (79,0) | (77,0) | (78,0) |

Each dimension is **three times** the first number. These costs apply to the named uninterrupted test. They do not bound the dimension of a dial which receives a kick on each payment.

**If a reading can err.** For pure launches, suppose each prescribed label succeeds with probability at least $1-\epsilon$, where $\epsilon<1/2$. A binary test for one of two different required labels has acceptance probabilities at least $1-\epsilon$ and at most $\epsilon$. Splitting the inner product with that effect and its complement and applying Cauchy–Schwarz gives overlap at most $2\sqrt{\epsilon(1-\epsilon)}$. Apply this to every pair of the $M=3m$ translates as in the exact proof. The Gram matrix has trace $M$ and squared Frobenius norm $\operatorname{Tr}(G^2)$ at most $M+4M(M-1)\epsilon(1-\epsilon)$. Its rank, hence the required dimension, is at least
$$\frac{M}{1+4(M-1)\epsilon(1-\epsilon)}.$$
This sensitivity estimate concerns errors of the sector test at the stated dates. A separate timing uncertainty would require a bound on phase speed.

## The last three readings test the calibration

At either prefix minimum the $3m$ vectors fill the space. The change at difference $m$ exists and is zero. Hence $U^m v_a$ is a phase times $v_a$. Indeed it is orthogonal to all positions $1,\ldots,m-1$ by the shorter differences and to both other launches at position zero by the observed change at $m$.

Write $U(tR)=\exp(2\pi i t F)$ with $U(R)=U$ and $\beta=\lambda_{\max}(F)-\lambda_{\min}(F)$. A constant shift of $F$ is immaterial. The [frequency proof](BAND.md) gives the following exact limits.

* At 5 with 231 dimensions and $\beta<152/77$, only $z=1$ works on the full book. At equality $z=5/2$ also works.
* At 0 with 222 dimensions and $\beta<219/74$, no $z$ works on the full book. At equality $z=1/3$ works.

The threshold examples concern the observers separately. **A joint fit at small bandwidth** uses $z=1$ and dimensions 240 and 231. It predicts a return ratio of two at 110. Extend the directed delays to previously empty readers after they keep their first unit. On A the [three-reader comparison](EDGE.md) at 186 gives $[13,14]_{186}/[7,8]_{186}=56+z$. The same strict fit at $z=1$ works on this expanded graph and predicts 57 there. The two ratios, measured independently, must differ by 55. Neither a minimum size nor a physical bandwidth is established by the books.

**A joint control at both prefix minima.** Choose $b=1315+5698j$ for any integer $j\ge0$, and $z=1/b$. At each observer use the untwisted $m$-position shift $S$. Choose a continuous generator giving $S^{13}$ in time $R/b$. Since $13b\equiv1$ modulo both 74 and 77, the clock advances by $S$ in one $R$. The last three readings now land 13 positions beyond their respective integer dates. The replay verifies every required offset, including these extra positions. Thus even the pair of minimum sizes permits infinitely many distinct ratios if the frequency band is free.

This gives two operationally different predictions for 110 from histories which agree on the specified dial tests. A measurement of the two return durations with an independent clock could distinguish them. None of the calculations uses service order as measured elapsed time.

Run `python3 -IBS size.py`, `python3 -IBS hand.py` and `python3 -IBS edge.py` from this directory.
