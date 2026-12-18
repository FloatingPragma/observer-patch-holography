# Effective 2+1D observer click histories and 3+1D holographic stable particles

[Research index](../README.md) · [Script](run.py) · [Receipt](receipt.json)

**Questions tested:** `2a · Observer measurements`, `2b · Emergent consensus universe`.

## Protocol and controls

This study separates the 2+1D effective field recorded on the sphere from the **stable 3+1D particles detected inside the holographic bulk reconstruction**, which differ structurally from the elementary 2+1D screen degrees of freedom:

- **Part A · 2+1D continuum from local observer click records (Level 3, `1,280` cells):** Observer `0` prepares a localized spin-up click impulse at its own patch; every observer `j` records only its local click probability $p_j(t)$ across local clock ticks `t ∈ [0, 3.6]`. Wavefront speed $v = d\theta/dt_{\mathrm{peak}}$, spacelike leakage ($t < \theta - 0.5$), and antipodal refocusing amplitude relative to the equator are measured and compared against `control_no_spin_conn` ($\Omega_{xy} = I_2$) and `control_v5_15_16_punctured` (`v5`'s `15/16` seam mask).
- **Part B · 3+1D holographic bulk wavepackets and stability census (Level 3):** Applies OPH's two-channel normal-translation bulk map ($\Phi_z(t) = \cos(q z) A + (\sin(q z)/q) B$) directly to discrete `v6` Level 3 surface records to track reconstructed wavepackets along emergent depth `z ∈ [0, π]` across four channels: (0) bare 2+1D screen fermion $\psi$, (1) 3+1D massless spin-1 photon $J_0 = :\!\psi^\dagger\psi\!:$, (2) 3+1D massive spin-1/2 charged fermion $:\!\phi\psi\!:$ (`M = 4.0`), and (3) 3+1D massless spin-0 composite boson $:\!\phi^2\!:$.

## Measurements

### Part A · 2+1D observer click records (Level 3)

| Configuration | Wavefront speed `c` | Light-cone `r` | Max spacelike leak | Antipode peak `t` | Antipode / equator focus |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `v6_spin12_clicks` | `1.0000` | `1.00000` | `0.0006` | `3.35` | `5.15×` |
| `control_no_spin_conn` | `0.9520` | `0.99978` | `0.0125` | `3.25` | `4.55×` |
| `control_v5_15_16_punctured` | `1.0717` | `0.98015` | `0.0011` | `3.55` | `0.13×` |

Omitting $\Omega_{xy}$ degrades speed (`0.9520`) and raises spacelike leakage `20×`, while `v5`'s `15/16` seam punctures collapse antipodal refocusing by `40×` (`0.13×` vs. `5.15×`).

### Part B · 3+1D reconstructed bulk particles vs. 2+1D screen modes (Level 3)

| Reconstructed channel | `v_z` measured | `v_z` 3+1D prediction | `corr(z, t)` | Propagates in 3+1D bulk? | 3+1D stability classification |
| :--- | :--- | :--- | :--- | :--- | :--- |
| Bare 2+1D screen fermion $\psi$ | `0.0000` | (`0.9959`) | `0.00000` | No (`1` line) | Screen-only mode, absent as a 3+1D bulk particle |
| 3+1D spin-1 photon ($J_0 = :\!\psi^\dagger\psi\!:$) | `0.9613` | `0.9600` (`0.14%` err) | `1.00000` | Yes (`Δz = 1.153`) | Stable (massless, exact `U(1)_em` Ward protection) |
| 3+1D massive spin-1/2 fermion ($:\!\phi\psi\!:$, `M=4`) | `0.7747` | `0.7195` (`7.7%` err) | `1.00000` | Yes (`Δz = 0.930`) | Stable (lightest state carrying conserved electric charge `Q`) |
| 3+1D spin-0 boson ($:\!\phi^2\!:$) | `0.9607` | `0.9602` (`0.06%` err) | `1.00000` | Yes (`Δz = 1.153`) | Stable if massless; kinematically unstable above `2 M_f` |

In the broken electroweak phase (`research/mass`), the massless photon and the lightest charged 3+1D fermion remain stable by exact charge conservation and absence of lighter decay channels, whereas massive `W`, `Z`, and heavy scalar excitations above the light-fermion pair threshold are kinematically unstable.

## Missing comparisons

- Tracking interacting 3+1D bulk decay widths and bound-state lifetimes directly inside a unified many-body `v6` simulation on Level 2–3 is unclosed.
