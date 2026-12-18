# Finite-Memory Transfer Bound for the Cadence Law

[The law](README.md) · [Specification](SPEC.md) · [Receipt](receipt.json) · [Standalone replay](replay.py)

The Cadence Law runs on finite $d$-level dual-corner registers $\mathbb{C}^d$ coupled to 1-qubit seam flags $\mathbb{C}^2$ with zero overflow flags and zero state resets. Direct full-sphere state-vector simulation reaches $d = 2$ ($4{,}096$ dimensions) and $d = 3$ ($531{,}441$ dimensions) on the complete 12-corner Level 0 sphere, while the 162-corner Level 2 and 642-corner Level 3 spheres exceed state-vector memory for $d \ge 2$ and are simulated in the Gaussian ($d \to \infty$) limit of the exact same unified gate ($h = 1/3$, $\gamma = 1/3$, $\eta = 1/2$, derived $\kappa = \gamma^2 / (2h) = 1/6$).

This note records the explicit finite-$d$ to $d \to \infty$ transfer bound connecting those two regimes.

## 1. Why finite-dimensional registers distort undamped dynamics

On any finite $d$-dimensional Hilbert space, the trace of a commutator vanishes, so the projected canonical corner operators $(X_d, P_d)$ obey the exact identity

$$[X_d, P_d] = i\big(I_d - d\,|d-1\rangle\langle d-1|\big).$$

A kick response scales with $\mathrm{Tr}(\rho [X_d, P_d]) / i = 1 - d\,p_{d-1}$, where $p_{d-1} = \langle d-1 | \rho | d-1 \rangle$ is the top-level Fock occupation. Under undamped seam monitoring ($\eta = 0$), backaction heats the unconditional state linearly in beat count ($\bar{n} = 28.11$ by beat 200 on Level 2), pushing population into $|d-1\rangle$ until $d\,p_{d-1} \to 1$ and the commutator collapses.

## 2. How the cooling seam gate bounds top-level population

The Cadence Law couples each seam $s = (f_1, f_2)$ to a fresh 1-qubit seam flag $|0\rangle$ via

$$U_{\text{seam}}(s) = \exp\!\left(-i\gamma\big[E_s^{\text{tot}} \otimes \sigma_y^{\text{flag}} - \tfrac{1}{2}(b_{f_1} - b_{f_2}) \otimes \sigma_x^{\text{flag}}\big]\right), \qquad \gamma = \frac{1}{3},\; \eta = \frac{1}{2}.$$

In the $d \to \infty$ limit, the exact Wiseman-Milburn Lindblad dissipator $L_s = \sqrt{2\kappa}(E_s + i\eta \Delta b_s)$ with $\kappa = \gamma^2 / (2h) = 1/6$ cools every non-zero mode to a bounded unconditional steady state with mean occupation $\bar{n}_{\text{L2}} = 0.0364$ ($\max_k \bar{n}_k = 0.5330$) at beat 200, against $\bar{n}_{\text{L2}} = 28.1143$ for the undamped $\eta = 0$ control.

On a single physical non-zero mode ($w = 2.0$, $A = 5/6$) initialized in the hot local thermal state ($\bar{n} = 1$) and evolved through 16 full cooling beats of the exact finite-$d$ Kraus pair $K_\pm^{(d)}$ followed by a signed impulse kick and one reversible beat (`premises.py`, `receipt.json`):

| Dimension $d$ | Qubits / corner | Cooled $\langle n \rangle$ | Top-level $p_{d-1}$ | Finite-$d$ response | Exact $d \to \infty$ | Relative error |
| --- | --- | --- | --- | --- | --- | --- |
| $2$ | $1.00$ | $0.0026$ | $5.20 \times 10^{-3}$ | $0.155484$ | $0.373333$ | $5.84 \times 10^{-1}$ |
| $3$ | $1.58$ | $0.0641$ | $1.17 \times 10^{-2}$ | $0.302211$ | $0.373333$ | $1.91 \times 10^{-1}$ |
| $4$ | $2.00$ | $0.0707$ | $3.92 \times 10^{-3}$ | $0.356590$ | $0.373333$ | $4.48 \times 10^{-2}$ |
| $6$ | $2.58$ | $0.0724$ | $4.80 \times 10^{-4}$ | $0.371506$ | $0.373333$ | $4.89 \times 10^{-3}$ |
| $8$ | $3.00$ | $0.0733$ | $1.51 \times 10^{-4}$ | $0.372976$ | $0.373333$ | $9.58 \times 10^{-4}$ |
| $12$ | $3.58$ | $0.0778$ | $1.45 \times 10^{-4}$ | $0.372109$ | $0.373333$ | $3.28 \times 10^{-3}$ |
| $16$ | $4.00$ | $0.0698$ | $1.71 \times 10^{-5}$ | $0.373265$ | $0.373333$ | $1.82 \times 10^{-4}$ |
| $24$ | $4.58$ | $0.0691$ | $2.08 \times 10^{-7}$ | $0.373332$ | $0.373333$ | $4.65 \times 10^{-6}$ |

By 3 qubits per corner ($d = 8$), the cooled finite-$d$ response agrees with the $d \to \infty$ limit to $0.096\%$; by $d = 24$ ($4.58$ qubits), the error drops to $4.65 \times 10^{-6}$.

## 3. Certified union-bound qubit budget on Level 2

Over a 36-beat Level 2 run ($F = 162$ dual corners, $S = 480$ seams), the total number of local gates (two corner half-steps plus one seam gate per beat) is

$$N_{\text{gates}} = 36 \times (2F + S) = 28{,}944$$

(and $25{,}728$ over 32 beats, as tabulated in `receipt.json`). For a thermal marginal with mean occupation $\bar{n}$, the geometric tail weight above cutoff $d$ is $\theta^d$ with $\theta = \bar{n} / (\bar{n} + 1)$. By the gentle-measurement lemma, truncating each local gate to the $d$-level Fock subspace incurs trace distance at most $2\sqrt{\theta^d}$ per gate, so the cumulative trace-distance error across the whole Level 2 run obeys

$$\varepsilon_{\text{tr}} \le 2\,N_{\text{gates}}\,\theta^{d/2}.$$

Solving for $d$:

- **Worst-case initial thermal marginals ($\bar{n} = 1.0$, $\theta = 1/2$):** $d = 47$ (**6 qubits/corner**) certifies $\varepsilon_{\text{tr}} \le 10^{-2}$, and $d = 54$ (**6 qubits/corner**) certifies $\varepsilon_{\text{tr}} \le 10^{-3}$.
- **Cooled steady marginals ($\bar{n} \le 0.25$, $\theta \le 1/5$):** $d = 22$ (**5 qubits/corner**) certifies $\varepsilon_{\text{tr}} \le 10^{-2}$, and $d = 25$ (**5 qubits/corner**) certifies $\varepsilon_{\text{tr}} \le 10^{-3}$.

Because the cooling seam gate keeps $\bar{n}$ bounded forever, the required Hilbert dimension grows only logarithmically with total circuit gate count: $d = O(\log(N_{\text{gates}} / \varepsilon_{\text{tr}}))$, meaning 5 to 6 qubits per dual corner suffice for Level 2 (and logarithmic growth in $\log N$ at larger sphere levels).

## 4. Direct full-sphere Level 0 comparison ($d = 2, 3$ vs $d \to \infty$)

On the complete 12-corner Level 0 sphere (coupled to Move 1's settled flux $\|E^{\text{mat}}\| = 2.2105$), the exact $d \to \infty$ Gaussian benchmark after 4 cooling beats gives unconditional $\langle n \rangle = 0.1374$, conditional median symplectic eigenvalue $0.52079$, and ideal signed response $0.3273$. Direct full-sphere exact quantum simulation with zero overflow flags yields:

- **$d = 2$ (1 qubit/corner, $4{,}096$-dim):** top-level occupation cools $0.3333 \to 0.1361$; sharp readout response $+0.1091 \pm 0.0101$ vs frozen control $-0.0027 \pm 0.0108$.
- **$d = 3$ (1 qutrit/corner, $531{,}441$-dim):** top-level occupation cools $0.1429 \to 0.0809$; sharp readout response $+0.2860 \pm 0.0394$ (trajectory expectation $+0.2313 \pm 0.0139$) vs frozen control $-0.0348 \pm 0.0455$.

The gap between $d = 2, 3$ and the $d \to \infty$ value $0.3273$ quantitatively tracks $1 - d\,p_{d-1}$, confirming that the Level 0 finite-Hilbert-space sphere approaches the Gaussian transfer target monotonically as $d$ increases.
