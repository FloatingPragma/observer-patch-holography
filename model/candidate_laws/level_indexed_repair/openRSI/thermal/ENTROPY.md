# Entropy and purity of a thermal clock with one hit

**2a · [PC-008733](https://openrsi.foundation/openrsi-physics/commons/p/PC-008733/).** A binary clock gives one yes in n equally spaced samples, with the hit equally likely in each position. A closed Gibbs model of this experiment needs a multiple of n levels. If the laboratory independently bounds the entropy or purity of the same preparation, the clock can require several copies of those n levels. The following dimension test is sharp at every finite positive temperature.

For example, on the [39-issue question at observer 10](PAYMENTS.md#what-changes-on-the-observers-issue-clock), suppose the proposed period is $2\pi\beta\hbar/\log 2$. An independent upper bound of $1/10$ on purity would raise the minimum from 39 to **156** levels. An independent lower bound of $\log 18$ on von Neumann entropy would raise it to **195**. These are conditional examples. The signed books establish the sequence and its issue count. They do not supply an entropy or purity reading, a temperature or a proper duration.

## The comparison

Use the hypotheses of [the sharp clock](HEAT.md). Fix $n\ge2$, one Hamiltonian H, the full Gibbs preparation $\rho=e^{-\beta H}/Z$ with $0<\beta<\infty$, and one yes projector P. Use a positive sample spacing $\Delta$ and write $\tau=n\Delta$ for a full period. This is one step longer than the span of n dates. Use natural logarithms and $k_B=1$.

The exact one-hit data can be imposed by the mean $1/n$ and the unsymmetrized two-point readings, or by the actual sequential projective test specified in the linked proof. We use its conclusion. The translates of P resolve the identity into n orthogonal projectors of the same rank, and $U=e^{-iH\Delta/\hbar}$ permutes them cyclically. On each eigenspace of $U^n$ all n roots of that eigenvalue occur for U with equal multiplicity. In particular $d=mn$ for a positive integer m.

Put
$$
 g=\frac{2\pi\hbar}{\tau},\qquad z=e^{-\beta g},\qquad
 p_j=\frac{z^j}{\sum_{a=0}^{n-1}z^a}\quad(0\le j<n).
$$
Let $H_\alpha(p)$ denote the Rényi entropy $\log(\sum_j p_j^\alpha)/(1-\alpha)$, using the Shannon limit at $\alpha=1$. Let $S_\alpha(\rho)$ be the same function of the Gibbs eigenvalues, so $S_1$ is the von Neumann entropy. Define the purity of the n-level distribution by
$$
 Q_n=\sum_jp_j^2=\frac{1-z}{1+z}\frac{1+z^n}{1-z^n}.
$$
Then
$$
 \boxed{\displaystyle
 S_\alpha(\rho)\le\log m+H_\alpha(p)\quad(\alpha>0),
 \qquad \operatorname{Tr}\rho^2\ge Q_n/m .}
$$

## Proof by ordering the energies

In each eigenspace of $U^n$ group the energy eigenvectors into lists with one vector from each root of U. There are m lists in total. Within each, any two energies differ by an integer multiple of g, and none coincide because their roots differ. On sorting one list, its successive spacings are therefore at least g.

Let $b_j$ be the conditional Gibbs probabilities on this sorted list. Since $b_{j+1}/b_j\le z$, the ratios $b_j/p_j$ are nonincreasing. They average to one with weights $p_j$, so the total b mass on each initial segment is at least its p mass. In other words b majorizes p.

Write $u_i$ for the Gibbs mass of list i. The complete spectrum of $\rho$ majorizes the concatenation of $u_i p$, since each list can be mixed separately. Averaging the list index uniformly at each j then yields m copies of $p/m$. Thus the complete spectrum majorizes that last vector. Entropy cannot decrease under such mixing, by concavity of $-x\log x$ and the power-sum inequalities for the other orders. The sum of squares cannot increase. This proves both bounds.

For equality take m identical copies of energies $jg$, one for each list. In each copy take P to project onto the equal-amplitude superposition of the n energy vectors. Its translates are the Fourier basis and the measured phase is uniform because the Gibbs density is diagonal in energy. The direct sum with equal copy weights realizes all the equalities simultaneously, including for the sequential test.

## Sharp minimum with independent information

An entropy lower bound $S_\alpha(\rho)\ge S_*$ and a purity upper bound $\operatorname{Tr}\rho^2\le Q_*$ with $Q_*>0$ give exactly
$$
 d_{\min}= n\max\left\{1,\left\lceil e^{S_*-H_\alpha(p)}\right\rceil,
                  \left\lceil Q_n/Q_*\right\rceil\right\}.
$$
Drop any term whose bound is unavailable. The common equality example proves sufficiency for these one-sided bounds. A specified full density matrix or exact entropy can impose additional constraints.

Conversely, take an independently proposed maximum dimension $d_0$ and put $m_0=\lfloor d_0/n\rfloor$. If $m_0=0$ the clock is impossible. Otherwise a measured purity ceiling requires $Q_n\le m_0 Q_*$. This gives a test of the elapsed period. In particular, if $m_0Q_*<1$, then
$$
 \tau>\frac{\pi\beta\hbar}{\operatorname{artanh}(m_0 Q_*)}
$$
because $Q_n=\tanh(\pi\beta\hbar/\tau)\coth(n\pi\beta\hbar/\tau)$. The exact test uses $Q_n$ itself. The ratio of probabilities at a shorter period to those at a longer period decreases strictly with j, so the shorter-period distribution strictly majorizes the longer one. Thus $Q_n$ falls continuously from 1 to $1/n$ as the period grows. For $1/n<m_0Q_*<1$ the unique period with $Q_n=m_0Q_*$ is the sharp minimum. For $m_0Q_*\le1/n$ no finite period suffices.

## Exact examples on the two clocks at 10

On the [paired admissions](PAYMENTS.md) at bounded Level 202, opening 1486, command 0, ask whether 10 makes its first issue after the grant to collector 42. Counting just the first issues gives one yes in 20 admissions. Counting every issue, with later issues marked no, gives one yes in 39 issues. Use the uniform phase average and test each timing interpretation separately.

Take $z=1/2$, equivalently $\tau=2\pi\beta\hbar/\log 2$. The entropy column uses $S_1$.

| Sampling at 10 | Clock alone | Purity at most $1/10$ | Entropy at least $\log 18$ | Both bounds |
|---|---:|---:|---:|---:|
| First issue in each admission | 20 | 80 | 100 | 100 |
| All issues | 39 | 156 | 195 | 195 |

For both n, $Q_n=(2^n+1)/(3(2^n-1))$ lies strictly between $3/10$ and $4/10$, requiring four lists for the purity test. Also
$$
 0<\log 4-H_1(p)
 =-\log(1-2^{-n})+\frac{n\log2}{2^n-1}
 \le\frac{n+1}{2^n-1}<\frac1{10}\le\log(10/9).
$$
Thus four lists fall short of $\log 18$, while five suffice. The comparisons are exact.

**Control and scope.** Varying the number of identical lists leaves every clock output distribution unchanged while changing the purity and entropy. The phase histogram therefore cannot certify either input. A purity experiment could measure the expectation of the swap of two independently prepared complete copies, if such access is available. A measurement on a subsystem alone generally gives a different purity. For a proposed horizon description, identifying a thermodynamic area entropy with a state entropy or a bound on dimension requires separate physical evidence. No such identification enters this proof.

Run `python3 -IBS entropy.py`. The [standard-library replay](entropy.py) reads both priority orders, checks the single-hit comparisons and the example thresholds, and tests the mixing argument on equal and unequal energy lists.
