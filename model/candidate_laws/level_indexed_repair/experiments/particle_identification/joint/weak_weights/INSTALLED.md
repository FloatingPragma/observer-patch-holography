# Can two weak pulses distinguish a doublet from the installed cell?

At the specified pulse amplitude, an upper weak doublet gives an up click with probability zero and a down click with probability 1/4. An equal mixture of two available cell preparations gives exactly those singles and the same mean weak weight. A second down click on the **same target after the first click** separates them. Its joint probability per original enrollment is 1/8 for the mixture and zero for the doublet.

### Where the cell prediction comes from

Let $P$ be the rank-three projector of the installed icosahedral port chart. Use the two commands $z=P e_0$ and $x=P e_1-z(z^T P e_1)/(z^Tz)$. For each command take the Hermitian matrix $H=iD(v)$ from the installed port response, then divide by $\sqrt{\mathrm{tr}(H^2)/2}$ to obtain unit-normalized $J_z,J_x$. Set $J_y=[J_z,J_x]/i$. The checker recovers the cyclic commutators and verifies $J_x^2+J_y^2+J_z^2=2(P\oplus 0)$ on all 13 complex coordinates. The cell contains one weak triplet and ten weak singlets. The triplet has $J_z$ weights $+1,0,-1$. The checker replays the sector calculation in exact integer pairs and compares the normalized complex matrices to absolute tolerance $10^{-12}$. [Installed actuator](../../../../ports.py) · [Sector calculation](../../../spectrometer/symmetry/README.md)

### What the two exposures predict

Use the same calibrated measurement twice, with successful transitions $K_u=\eta(J_x+iJ_y)$ and $K_d=K_u^\dagger$. The remaining outcome has effect $I-K_u^\dagger K_u-K_d^\dagger K_d\ge 0$ at $\eta=1/2$. The joint two-down probability is $\mathrm{tr}[\rho(K_d^2)^\dagger K_d^2]$. Both pulses act before any reset.

| Preparation | Up | Down | Two down |
|---|---:|---:|---:|
| Installed highest triplet weight | 0 | 1/2 | 1/4 |
| Installed weak singlet | 0 | 0 | 0 |
| Equal mixture of the first two | 0 | 1/4 | 1/8 |
| Comparison upper doublet | 0 | 1/4 | 0 |

The exclusion covers **every density matrix** on this installed cell. Write $w_+,w_0,w_-$ for its three triplet populations. Then $p_d=2\eta^2(w_++w_0)$, $p_u=2\eta^2(w_-+w_0)$, and $p_{dd}=4\eta^4w_+$. Thus $p_u=0$ and $p_d=1/4$ force $w_+=1/2$ at the chosen amplitude and yield $p_{dd}=1/8$, including in the presence of coherences. For singles measured with $p_u\le\epsilon_u$, $p_d\ge 1/4-\epsilon_d$, the same calculation gives $p_{dd}\ge 1/8-(\epsilon_u+\epsilon_d)/2$. The doublet prediction follows from $J_-^2=0$.

### Physical comparison still needed

The calculation uses the law's installed generator matrices. The pulse transitions, their gains and a retained target are supplied apparatus here. A Level 202 measurement would have to calibrate the successful transition on the same enrolled target, check detection and loss on both pulses, and report joint counts against the number originally enrolled. Single-pulse rates alone leave the post-click target unresolved. A measured rejection would exclude this ordinary installed representation with this instrument. Identifying an emergent matter doublet, including a possible projective action, would still require an independently calibrated weak action on that matter preparation. [Native actuation check](../../photon/gateways/actuation/README.md)

A pair of these triplets admits a four-dimensional retained sector with two independently generated doublet actions. Three product-state comparisons can identify its filter. A constrained differential pulse on the retained matter is a further measurable premise. [Pair calculation and detector tests](PAIR.md)

Run `python3 -IB installed.py` in this directory with NumPy available. [Checker](installed.py)
