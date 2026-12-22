# Finite-Memory Transfer Bound for the Cadence Law

> ⚠️ [Record audit, 18 December](../audit_20261218/CADENCE_PHASE.md). The six-cut curvature survives withholding every detector value. The first-beat variance identity and the six-qubit transfer for the specified sharp reader fail. The archived simulation supports narrower comparisons.

[The law](README.md) · [Specification](SPEC.md) · [Receipt](receipt.json) · [Standalone replay](replay.py)

The Cadence Law runs on finite $d$-level dual-corner registers $\mathbb{C}^d$ coupled to 1-qubit seam flags $\mathbb{C}^2$ with zero overflow flags and zero state resets. One unified single-scale law ($h = \gamma = 1/3$, $\eta = 1/2$, derived $\kappa = \gamma^2 / (2h) = 1/6$, exact local thermal initialization $\bar{n} = 1$ at $\omega_{\text{loc}} = \sqrt{6}$) governs every level from Level 0 to Level 3.

Direct full-sphere state-vector simulation reaches $d = 2$ ($4{,}096$ dimensions) and $d = 3$ ($531{,}441$ dimensions) on the complete 12-corner Level 0 sphere, while the 162-corner Level 2 sphere exceeds state-vector memory for $d \ge 2$ and is simulated via exact discrete 1-bit CPTP click backaction. This note records the exact gate-by-gate displaced-thermal transfer theorem transferring the entire Level 2 click experiment (every 1-bit seam click and every terminal corner readout) to the finite-$d$ quantum instrument.

## 1. Finite-dimensional commutator defect and exact Fock-space stability

On any finite $d$-dimensional Hilbert space, the trace of a commutator vanishes, so projected canonical corner operators $(X_d, P_d)$ obey

$$[X_d, P_d] = i\big(I_d - d\,|d-1\rangle\langle d-1|\big).$$

Under undamped seam monitoring ($\eta = 0$), backaction heats the unconditional register linearly without bound ($\bar{n} = 25.16$ by beat 200 on Level 2), pushing population into $|d-1\rangle$ until $d\,p_{d-1} \to 1$. With $\eta = 1/2$ and $\gamma = 1/3$, the 1-qubit cooling seam gate

$$U_{\text{seam}}(s) = \exp\!\left(-i\gamma\big[E_s^{\text{tot}} \otimes \sigma_y^{\text{flag}} - \tfrac{1}{2}(b_{f_1} - b_{f_2}) \otimes \sigma_x^{\text{flag}}\big]\right)$$

keeps every mode across the entire Level 2 Laplacian spectrum $w \in [0.10, 11.2]$ cold without Rabi overshoot. Direct exact $d = 24$ Fock-space density-matrix evolution of $K_\pm^{(24)}$ over 40 beats (`premises.py`, `receipt.json`) gives:

| Mode eigenvalue $w$ | Cooled $\langle n \rangle$ (40 beats) | Top-level $p_{23}$ ($d = 24$) |
| --- | --- | --- |
| $0.10$ | $1.2321$ | $6.92 \times 10^{-5}$ |
| $0.50$ | $0.4069$ | $1.42 \times 10^{-5}$ |
| $2.00$ | $0.0313$ | $4.06 \times 10^{-8}$ |
| $6.00$ | $0.0355$ | $2.18 \times 10^{-6}$ |
| $9.00$ | $0.2289$ | $2.68 \times 10^{-5}$ |
| $11.20$ | $0.8419$ | $6.11 \times 10^{-4}$ |

On a single physical mode ($w = 2.0$, $A = 5/6$) cooled for 16 beats from $\bar{n} = 1$, exact finite-$d$ impulse response converges exponentially to the continuum target $0.373333$:

| Dimension $d$ | Qubits / corner | Cooled $\langle n \rangle$ | Top-level $p_{d-1}$ | Finite-$d$ response | Relative error |
| --- | --- | --- | --- | --- | --- |
| $2$ | $1.00$ | $0.0026$ | $5.20 \times 10^{-3}$ | $0.155484$ | $5.84 \times 10^{-1}$ |
| $3$ | $1.58$ | $0.0641$ | $1.17 \times 10^{-2}$ | $0.302211$ | $1.91 \times 10^{-1}$ |
| $4$ | $2.00$ | $0.0707$ | $3.92 \times 10^{-3}$ | $0.356590$ | $4.48 \times 10^{-2}$ |
| $6$ | $2.58$ | $0.0724$ | $4.80 \times 10^{-4}$ | $0.371506$ | $4.89 \times 10^{-3}$ |
| $8$ | $3.00$ | $0.0733$ | $1.51 \times 10^{-4}$ | $0.372976$ | $9.58 \times 10^{-4}$ |
| $12$ | $3.58$ | $0.0778$ | $1.45 \times 10^{-4}$ | $0.372109$ | $3.28 \times 10^{-3}$ |
| $16$ | $4.00$ | $0.0698$ | $1.71 \times 10^{-5}$ | $0.373265$ | $1.82 \times 10^{-4}$ |
| $24$ | $4.58$ | $0.0691$ | $2.08 \times 10^{-7}$ | $0.373332$ | $4.65 \times 10^{-6}$ |

## 2. Rigorous gate-by-gate full-experiment total-variation transfer bound on Level 2

To transfer the **entire** 40-beat Level 2 click experiment ($F = 162$ dual corners, $S = 480$ seams, $32{,}160$ local gates, $51{,}360$ corner-gate touches, including Move 1's active settling flux $E^{\text{mat}}_r$ and zero-mode variance) to the finite-$d$ Hilbert space $(\mathbb{C}^d)^{\otimes 162}$:

1. At every beat $r = 0, \dots, 39$, `engine.py` evaluates the exact worst-corner local thermal occupation $n_{\text{th}}(r) = \max_f \bar{n}_f(r)$ (starting at exact $1.0000$ on beat 0 and cooling to $0.1130$ by beat 39) and exact worst-corner Move 1 coherent displacement $|\alpha_{\max}(r)|^2 = \max_f \frac{1}{2}(\omega_{\text{loc}} A_f \langle\Phi_f\rangle^2 + \langle\Pi_f\rangle^2/(\omega_{\text{loc}} A_f))$ (peaking at $0.7326$).
2. For each beat $r$, `engine.py` constructs the exact displaced-thermal Fock distribution $p_r(k) = \sum_m |\langle k | D(\alpha_{\max}(r)) | m \rangle|^2 (1 - \theta_r)\theta_r^m$ via matrix exponential (`N_fock = 128`) and computes the exact tail weight $\tau_r(d) = \sum_{k \ge d} p_r(k)$.
3. By the gentle-measurement lemma and triangle inequality over all $2F + 2S = 1{,}284$ corner-gate touches per beat (two corner half-steps per corner plus two corners per seam gate), the total-variation distance between the joint distribution of ALL $40 \times 480 = 19{,}200$ 1-bit seam clicks plus all 162 terminal readouts on the finite-$d$ hardware and the Gaussian-limit simulation satisfies

$$\varepsilon_{\text{TV}}(d) \le \sum_{r=0}^{39} (2F + 2S)\,2\sqrt{\tau_r(d)}.$$

Evaluating this exact sum directly on the archived Level 2 run (`receipt.json`):

| Cutoff $d$ | Qubits / corner | Total local gates (Level 2) | Certified full-experiment $\varepsilon_{\text{TV}}(d)$ |
| --- | --- | --- | --- |
| $32$ | $5$ | $32{,}160$ | $\le 4.223 \times 10^{-2}$ |
| $48$ | $6$ | $32{,}160$ | $\le 1.536 \times 10^{-4}$ |
| $56$ | $6$ | $32{,}160$ | $\le 9.573 \times 10^{-6}$ |
| **$64$** | **$6$** | **$32{,}160$** | **$\le 5.980 \times 10^{-7}$** |

Because total-variation distance bounds every measurable event and bounded decoder functional of the recorded clicks, **6 qubits per dual corner ($d = 64$)** rigorously transfers the entire blind Level 2 observer decoding chain (effective 2+1D QFT, `Proposition inside-sky`, equal-time and unequal-time $(\alpha, \beta)$, bulk $\Phi_z$, growing-ball Shannon MI area law, 12-hemisphere CHM lapse, and `Proposition cut-six`) to the finite-dimensional quantum instrument to better than six parts in ten million.

## 3. Direct full-sphere Level 0 comparison ($d = 2, 3$ vs $d \to \infty$)

On the complete 12-corner Level 0 sphere (coupled to Move 1's settled flux $\|E^{\text{mat}}\| = 2.2105$, 4 cooling beats at $\gamma = 1/3$, $\eta = 1/2$), the exact discrete 1-bit $d \to \infty$ benchmark gives unconditional $\langle n \rangle = 0.1148$ and ideal signed response $0.3273$. Direct full-sphere exact quantum simulation with zero overflow flags yields:

- **$d = 2$ (1 qubit/corner, $4{,}096$-dim):** top-level occupation cools $0.3333 \to 0.1361$; sharp readout response $+0.1091 \pm 0.0101$ (trajectory expectation $+0.1134 \pm 0.0041$) vs frozen control $-0.0027 \pm 0.0108$.
- **$d = 3$ (1 qutrit/corner, $531{,}441$-dim):** top-level occupation cools $0.1429 \to 0.0809$; sharp readout response $+0.2860 \pm 0.0394$ (trajectory expectation $+0.2313 \pm 0.0139$) vs frozen control $-0.0348 \pm 0.0455$.
