# Does low Boltzmann entropy tell a reader where the record will be?

**[PC-000313](https://openrsi.foundation/openrsi-physics/commons/p/PC-000313/) · 2a · A counterexample to sufficiency under the general assumptions.** Alice tests interference of three equally prepared pointer qubits. Bob and Carol try to infer a pointer's sign from separate collections of environment cells. One low-entropy preparation, **one uniform random vector** in that subspace and one closed Hamiltonian give these three answers together, with probability tending to one. The pointer couplings are identical under exchange of the three channels.

| Pointer | Local fringe visibility | What the cells tell a reader |
|---|---|---|
| S | Tends to zero | Many disjoint small collections each give the sign with vanishing error. The same detector works throughout the interval without a time input. |
| T | Tends to zero | With time and initial labels calibrated, 90% success requires **more than half** the cells. Without label calibration even the complete environment gives a fair guess on average. |
| R | Tends to one | Even a calibrated reader of everything outside R has vanishing advantage. |

The estimates hold for $32\le t\le N^{1/3}$ in the supplied evolution units, for large even $N$. Persistence means reliable retrieval at any chosen interrogation in this interval on fresh preparations. It makes no assertion about repeated destructive measurements. Each sign is the outcome Alice would obtain on measuring the corresponding pointer's conserved $Z$. The joint sign and cell readings commute. Alice tests fringes on separate runs by scanning the phase of an equatorial readout.

The [fragment calculation](FRAGMENTS.md) gives the sharp timed threshold and calibration cost. [Withholding the time](UNTIMED.md) changes how many label cells Bob needs. Reading another channel in the same cells removes the growing extra cost.

## The physical partition and the preparation

Use $N$ cells. Cell $j$ contains three pairs of qubits $(A_{uj},D_{uj})$, one per pointer $u=S,T,R$. A reader of a cell can use the six qubits there. In units with $\hbar=1$ let

$$
 H=\sum_{u=S,T,R} Z_u\sum_{j=1}^N
 (g_j Z_{A_{uj}}-h_j Z_{D_{uj}}),\qquad
 g_j=1+\frac{j-1/2}{N},\quad h_j=g_j-1/N.
$$

This is a commuting two-body model. Complex conjugation in the displayed real qubit basis reverses its unitary evolution. The qubits have this spinless time reversal. The interaction has long range. The coupling differences are deliberately small, although each edge has order-one strength.

Count $k$ negative $X$ readings on the S array $A_S$. Count $l$ failures of these four checks per cell, each required to have value $+1$ initially,

$$
 Z_{D_S},\quad Z_{D_T},\quad Z_{A_T} Z_{A_R},\quad Z_{A_T} Z_{D_R}.
$$

Here $l$ totals the failures over all cells. These commuting observables define actual macroscopic counts in a fixed physical partition. The ranks of their joint environmental bins are
$2^N\binom Nk\binom{4N}l$ in dimension $2^{6N}$. Indeed after choosing the failed checks and X signs, one free label remains per cell. Prepare the pointers in $|+x\rangle^{\otimes3}$ and impose $k=l=0$. The **full initial subspace**, including the pointer preparation, has dimension $2^N$. Equivalently one can refine the initial bin by three pointer X readings. Ignoring the pointer readings multiplies the environmental bin sizes by eight. Low entropy alone does not supply initially coherent pointers.

Write $z_j=\pm1$ for the common eigenvalue of $Z_{A_{Tj}},Z_{A_{Rj}},Z_{D_{Rj}}$. The initial vector is the fixed pointer and S product, both $D_S,D_T$ fixed at $Z=+1$, and

$$
 \sum_{z}\psi_z |z\rangle_{A_T}|z\rangle_{A_R}|z\rangle_{D_R}.
$$

Haar measure on the complex unit sphere of the coefficients is exactly the uniform measure on the entire prepared subspace. The three occurrences of a basis label encode one quantum register. A reader can decode it within each collected cell by two controlled bit flips. The unknown vector has never been cloned.

## The same thermodynamic readings

The counts have $l=0$ permanently. Conditional on S sign $s$, the S array becomes a product of $e^{-isg_jt Z}|+x\rangle$. Thus $k$ is a sum of independent Bernoulli variables with probabilities $\sin^2(g_jt)$. Neither the three signs nor the label vector changes this law. Even a **sequence** of count measurements gives identical joint distributions. Reversing $s$ conjugates every S evolution by the product of its X operators, which preserves the initial array and commutes with every count projector. The other channels commute with those projectors and disappear from the probabilities. Fringes below are computed on unmonitored runs.

For $m=2,4,8$ and $0<t\le N/8$ the geometric sum satisfies

$$
 \left|N^{-1}\sum_j e^{img_jt}\right|
 \le [N\sin(mt/(2N))]^{-1}\le \pi/(mt).
$$

In the stated window the mean fraction $k/N$ is within $\pi/(4t)$ of $1/2$. At each interrogation, Hoeffding's inequality puts $k/N$ in $[1/3,2/3]$ except with exponentially small probability. With natural logarithms the increase of Boltzmann entropy in units of $k_B$ is at least $N h_{\rm bin}(1/3)-O(\log N)$ by the binomial bound, where $h_{\rm bin}$ is binary entropy. At zero time $k=0$. This is an extensive entropy increase even though the four checks stay satisfied. It is not thermalization of every degree of freedom.

## Interference and entanglement

Put $G(z)=\sum g_j z_j$ and $J(z)=N^{-1}\sum z_j$. Conditional on T and R signs $v,w$, the decoded labels acquire the phase $e^{-it(vG+wJ)}$, apart from a common scalar. All three single-pointer diagonals remain equal. Twice the absolute off-diagonal entry gives the visibility

$$
 V_S=\left|\prod_j\cos(2g_jt)\right|,\quad
 V_T=\left|\sum_z|\psi_z|^2 e^{-2itG(z)}\right|,\quad
 V_R=\left|\sum_z|\psi_z|^2 e^{-2itJ(z)}\right|.
$$

For any diagonal phase $F$, the Haar mean of the matrix element is $2^{-N}\operatorname{Tr}F$ and its mean squared error is at most $1/(2^N+1)$ by the two-copy identity. This holds simultaneously to $o(1)$ error throughout the window for the two phase families. For example take a mesh of spacing $N^{-3}$, error $1/N$, apply the second moment bound and a union bound, then use the $4N$ Lipschitz bound for each matrix element. The same argument works for any fixed finite list of such bounded-rate generators.

The T mean is the S product before taking absolute values. The mean squared cosine is at most $1/2+\pi/(8t)$, so the product is exponentially small by the arithmetic-geometric mean inequality. The R mean is $\cos(2t/N)^N=1-O(t^2/N)$. The one-pointer entanglement entropies with the rest of the pure system are $h_{\rm bin}((1+V_u)/2)$. They start at zero. S and T approach $\log 2$ while R stays near zero. For R the two pure conditional branches of all the remaining qubits have trace distance $\sqrt{1-V_R^2}$. This bounds every reader's advantage over guessing by half that distance.

**Why discarding R is harmless here.** The Haar mean of $\langle J^2\rangle$ is $1/N$, with variance at most $1/(2^N+1)$ since $\|J\|\le1$. Hence typically $\langle J^2\rangle\le 2/N$. The norm change from the extra R phase on either branch is at most $t\sqrt{2/N}=o(1)$ throughout the shorter window. Each fragment's conditional output therefore differs by at most this trace distance from the ideal branch, even after mixing R signs. The distance between the two T signs changes by at most twice this amount. It justifies using the [timed threshold](FRAGMENTS.md) and the [untimed comparison](UNTIMED.md) without giving Bob the R sign.

## Reading S without knowing the interrogation time

There are $\lfloor N/m\rfloor$ disjoint readers of $m=\lceil C\log N\rceil$ cells, for sufficiently large fixed $C$. Each has a fixed list of couplings and a fixed measurement. No reader needs $\psi$ or an external time signal.

Use signed templates $q$ on both signs of the time interval with spacing at most $1/128$, including endpoints. Write $\tau=st$. On each collected $A_S$ choose X or Y by an independent fair coin. For outcome $d=\pm1$ score template $q$ by $2d\cos(2g_jq)$ on X or $2d\sin(2g_jq)$ on Y. Its expectation is $\cos(2g_j(\tau-q))$. Guess the sign of the template with the largest average score, using a fixed tie rule.

For the full array a nearest template has expected score at least $1-8/128^2$. Every opposite-sign template scores at most $\pi/(2\cdot64)$ by the geometric sum, since the separation is at least 64 and at most $2N^{1/3}$. Fix a partition for which each block average is within $1/8$ of the full average for **all grid pairs**. Such a partition exists. Randomly permute the cells into blocks. For one block sampling without replacement equals sampling with replacement conditional on no duplicate, an event of probability at least $1/2$ for large $N$. Hoeffding's exponential bound therefore loses at most a factor of two. A union bound over polynomially many blocks and grid pairs proves existence. Fix the partition before the run. Interpolation in $\tau$ costs at most $4/128$ per average. The expected gap exceeds $1/2$.

Conditional on the sign the measured scores are independent across cells and lie in $[-2,2]$. Another Hoeffding bound, with tolerance $1/5$, and a union bound over all templates and readers make the probability of any wrong reader tend to zero. The bound is uniform in the true time. The readers can all interrogate their separate blocks in the same run.

## What decides whether there is a record?

* **Change the correlations within the same bin.** Take the exceptional product of logical $|+x\rangle$ labels. After decoding, T now gives the same small-block signal as S up to a phase rotation per site of size at most $2t/N$ from R. Conditional on R the outcomes factor, so the same gap proof works. Taking one computational basis label instead makes both T and R fully visible in interference and gives no sign record in the labels. All thermodynamic count histories agree exactly. These two vectors are controls, not typical samples.
* **Change a constraint at equal entropy.** Require $Z_{A_T}Z_{D_R}=-1$ at every cell in place of $+1$, and count failures against that reference. This equally large subspace gives R the generator $2G-J$. The mean visibility amplitude is $\prod_j\cos(2(2g_j-1/N)t)$, exponentially small by the $m=8$ sum. The coarse entropy histories coincide. A measurement of the check orientation distinguishes the preparations. The Hamiltonian and physical partition stay fixed.
* **Remove a calibration.** At known time a reader told $\psi$ needs $N/2+1$ cells for 90% success on T. Averaging the input over $\psi$ makes each sign's state identical for a fixed detector, even with all cells. The information a program must supply is quantified in [the calibration bound](FRAGMENTS.md#what-calibration-costs).

More generally let $P$ be the preparation projector of rank $D$. For any fixed accessible effect $E$ the typical reading at time $t$ concentrates at $\operatorname{Tr}(P U_t^\dagger E U_t)/D$, with mean squared error at most $1/(D+1)$. Thus an externally specified finite list of detector predictions separated by fixed margins transfers to typical vectors by a union bound when the list has size $o(D)$. This also handles a polynomial time mesh here. For two equiprobable branches, applying the optimal binary test to the **averaged** branch outputs gives the best mean success of a fixed apparatus. A vector-dependent decoder is a separate resource. The projectors' orientation relative to the dynamics and the accessible effects matters even at the same rank.

## Scope and prior work

[Al-Khalili and Chen](https://arxiv.org/abs/2405.03418) frame the relation between the thermodynamic and entanglement boundary conditions. [Qian and Yu's earlier sectors](https://github.com/OpenRSI-Foundation/physics-commons/issues/3255) and [their single-macrospace construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/5197) already give counterexamples, including typical dephasing without small records. Their [proof](https://github.com/QingyunQian/OpenProblemHunter/blob/a3c0c27dfad841700ddf124be3995add50d8ac75/problems/PC-000313-extension/proof.md) separates the thermodynamic count from the dephasing label. Here three identically coupled probes in a **single draw** separate interference, readable records and protected coherence. The fixed readers, interval, correlated-branch threshold and time comparison specify what observers can retrieve.

The time-reversed preparation gives the corresponding outward behavior on the other side of the low-entropy boundary. No monotonicity for all time follows. R has a nonzero residual interaction of norm one on the code. Its protection depends on the correlations and rate cancellation over this window. The model supplies its partition, Hamiltonian, time unit, low-entropy constraint, initial pointer preparation, Haar measure and quantum probability rule. It does not decide which physical macrospaces or interactions describe our universe or whether a separate initial postulate is necessary for those systems.

For OPH, a [payment forecast](../switch/MEMORY.md) measures accessibility to a named observer. The theorem here is an external comparison model. No OPH receipt has been identified with $t$, and no fringe law has been inferred from a lost payment record.

Run **python3 -IBS check.py** for finite spin and count controls and **python3 -IBS fragment.py** for the moment and threshold checks. The asymptotic statements use the proofs above and in the linked calculations.
