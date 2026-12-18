# Research studies on reciprocal seam v6

[The law](../README.md) · [Specification](../SPEC.md) · [Dynamics](../dynamics.py) · [Scorecard](../SCORECARD.md) · [OpenWave](../openwave/README.md)

This directory holds ten runnable studies on the deposited Level 1 through Level 4 echosahedral spheres (`80` to `5,120` cells). Every study specifies the questions it tests (`1 · Substrate`, `2a · Observer measurements`, `2b · Emergent consensus universe`), pairs each reading with discriminating controls on the same geometry, and deposits a JSON receipt.

## Unified static law and particle dynamics studies

| Folder | Questions | Target property | Control | Receipt |
| :--- | :--- | :--- | :--- | :--- |
| [combined/](combined/README.md) | `1`, `2a`, `2b` | Unified `1024`-dim CPTP carrier, L1–L3 settling (`0` 6-sched mismatches), combined `1260`-dim L2 pentagon at frozen `(r=1, μ_0=1.25, g_0=1, λ_cyc=1)` with no-signalling, `SU(3)` flux confinement, `320/320` static `H_mouth`, and pure-fermion 3f baryon bulk decoding | `μ_0=0` gap control, `C1` load-evening-only baryon, `M1` local color Casimir, `λ_cyc=0` mouth sum, and bare 1f screen spike | [receipt.json](combined/receipt.json) |
| [dirac/](dirac/README.md) | `1`, `2a` | Curved-sphere spin-1/2 Wilson–Dirac spectrum on Levels 1–4 | Zero spin connection and `v5` `15/16` enrollment | [receipt.json](dirac/receipt.json) |
| [holography/](holography/README.md) | `2a`, `2b` | Per-observer 3+1D normal-translation decoding of $J_0$, $:\!\phi\psi\!:$, and 3-point vertices | `m=2` Yukawa gap, bare single-cell $\psi$, and $e^{-i L H^3}$ Gaussianizer | [receipt.json](holography/receipt.json) |
| [mass/](mass/README.md) | `1`, `2a` | Dynamical mass from $+\mu_0(\hat n_x - \bar n)^2$ and electroweak Meissner splitting on $\mathbb{C}^3 \oplus \mathbb{C}^2$ | Symmetric phase $\mu_0 \le \mu_c$ (`M = 0`) and split-doublet control | [receipt.json](mass/receipt.json) |
| [families/](families/README.md) | `1`, `2a` | Oriented cyclic `(0 → 1 → 2)` splitting of the 3D `G/4` tilt band and Jarlskog CP invariant | Simultaneous sum and T-even palindromic Trotter (`prop:cyclic`) | [receipt.json](families/receipt.json) |
| [plaquettes/](plaquettes/README.md) | `1`, `2a` | Cyclic pentagon+hexagon `U(1)` gauge+matter dynamics on a Level 2 9-cell patch | `v5` acyclic spanning tree and Branch 2 global `U(1)` matter | [receipt.json](plaquettes/receipt.json) |

## Observer-record foundation verifications

| Folder | Questions | Prior achievement verified on `v6` | Control | Receipt |
| :--- | :--- | :--- | :--- | :--- |
| [gauge_forcing/](gauge_forcing/README.md) | `1`, `2a` | Rank-12 observer click forcing, all 60 `A_5` / 120 `2I` closed loops on complete L1–L4 spheres, and exact $\mathbb{Z}_6$ descent across all 32 states of $\Lambda^\bullet(\mathbb{C}^3 \oplus \mathbb{C}^2)$ | Off-block mixing (`0.05`) and mis-calibrated hypercharge | [receipt.json](gauge_forcing/receipt.json) |
| [continuum_records/](continuum_records/README.md) | `2a`, `2b` | 2+1D click light-cone (`c = 1.000`, `5.15×` antipodal focus) and 3+1D reconstructed bulk particle wavepackets (`v_z` for stable 3+1D photon and massive charged fermion) | Bare 2+1D screen fermion (`v_z = 0`), zero spin connection, and `v5` `15/16` punctures (`0.13×`) | [receipt.json](continuum_records/receipt.json) |
| [causal_set/](causal_set/README.md) | `1`, `2b` | Six-schedule journal confluence, 42/42 masked consultation recovery, Hahn–Banach 4D bound (`+52`, `+116`), and 0-violation embedding into positively curved 4D ($\mathbb{R}\times S^3 / dS_4$) | Flat `2+1D` and flat `3+1D` (both excluded on `k = 3` panel) | [receipt.json](causal_set/receipt.json) |
| [desitter_observer/](desitter_observer/README.md) | `2a`, `2b` | `100%` inside-out ball inversion, `(-, +, +, +, +)` return-pair 3+1D de Sitter static patch (`N=200k` clicks), horizon perimeter area law (`r = 0.9954`), and entanglement first law | Planar 2D probes, decohered returns, thermal volume law, and raw report-count chord audit | [receipt.json](desitter_observer/receipt.json) |

## Unclosed research questions

1. **Full-sphere non-Abelian simulation:** Extending the exact `1,260`-dim combined Level 2 pentagon and four-cell `SU(3)_c` checks to coupled `SU(3)_c × SU(2)_L × U(1)_Y` dynamics across all five exterior modes and three families on an entire Level 2–4 sphere requires tensor-network or GPU collider methods.
2. **Scale running from finite spheres to Level 202:** Finite-sphere readings on Levels 1–4 probe UV cell-scale couplings (`g_0 = 1.0`, `sin^2 θ_W = 3/8`). Measuring infrared running of $\alpha_{\mathrm{em}}$, $\sin^2\theta_W$, and the QCD string tension toward Level 202 is unclosed.
3. **Quantitative 3+1D stable-particle masses and mixing:** Deriving quantitative lepton and quark mass ratios (`1 : 207 : 3477`, nucleon masses `938.3 / 939.6 MeV`) and CKM/PMNS angles inside the 3+1D holographic bulk from the `(2, 2, 2)` and `(1, 2, 3)` mouth distribution is untested.
4. **Interacting gravity backreaction (`G1–G6`):** Linking the vacuum horizon area law and modular first law to independent ruler/clock calibration and interacting proper-area response at fixed proper volume across moving observers is untested.
