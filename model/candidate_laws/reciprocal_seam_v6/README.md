# The reciprocal seam v6 candidate law

[Specification](SPEC.md) · [Registration](candidate.py) · [Geometry](geometry.py) · [Scorecard](SCORECARD.md) · [Research](research/README.md) · [OpenWave](openwave/README.md)

The reciprocal seam v6 candidate keeps the fixed echosahedral federation, twelve-port icosahedral cell, five-mode exterior code, and per-observer 3+1D normal-translation decoding of [reciprocal seam v5](../reciprocal_seam_v5/README.md). It modifies the repair rule in three targeted ways to remove `v5`'s dynamical bottlenecks:

1. **Curved-sphere $\mathrm{Spin}(2)$ Wilson–Dirac transport across all three exterior contacts**, replacing scalar-only hopping and quenched `1/16` seam punctures.
2. **Closed cyclic dual-face plaquettes ($-\beta\cos\Phi_f$) paired with repulsive load-evening Fock dynamics ($+\mu_0(\hat n_x - \bar n)^2$)**, replacing acyclic-tree-only release and enabling both neutral gauge radiation and dynamical mass generation.
3. **Oriented cyclic three-gateway Trotter steps (`0 → 1 → 2`) and unfiltered finite-patch holographic decoding**, breaking real-symmetric two-rate degeneracy (`prop:cyclic`) and removing the cubic $e^{-i L H^3}$ filter that erases three-point interactions.

`reciprocal_seam_v6` is a local research candidate under active testing. The repository default pin in [laws.py](../../executable_model/laws.py) is `reciprocal_seam_v5`, and no result transfers from `v5` by ancestry.

## What observer records on Levels 1–4 establish

**1 · Substrate.** Voronoi circumcenter $\mathrm{Spin}(2)$ transport satisfies Gauss–Bonnet to `5.51e-14` with zero $\mathbb{Z}_2$ branch-cut defects across Levels 1–4. Versioned observer journals on `v6`'s complete three-contact spheres are strictly confluent across six update schedules (`0` mismatches), closed chart loops return all **60** proper rotations (`A_5`) and **120** `2I` lifts on `100%` of homes, and all six elements of $\mathbb{Z}_6$ act as $+I_{32}$ (`4.78e-15`) across the 32-dimensional exterior algebra $\Lambda^\bullet(\mathbb{C}^3 \oplus \mathbb{C}^2)$ with integer charge on all 8 color singlets. On an extracted Level 2 nine-cell pentagon+hexagon patch, cyclic plaquettes transfer coherent neutral flux across the shared seam (`peak ΔE_hex = 2.709`) and split static inter-charge flux `50/50` (`max |E_e| = 0.52`). Oriented `(0 → 1 → 2)` gateway Trotter steps split the 3D `G/4` tilt band into three distinct rates with nonzero Jarlskog CP phase `J_CP`.

**2a · Observer measurements and 3+1D bulk particles.** Observer click contrasts across the 24 traceless analyzers preserve exact rank **12** and zero cross-block leakage across all 157 booked pulse programs, $\mathrm{Spin}(2)$ seam transport, and oriented cyclic gateway steps. Local observer click histories on Level 3 follow a 2+1D relativistic light cone (`c = 1.0000`, `r = 1.00000`, `5.15×` antipodal refocusing vs. `0.13×` on `v5`'s `15/16` punctured control). Inside the **3+1D holographic bulk reconstruction**, bare 2+1D screen fermions do not propagate in depth (`v_z = 0.0000`), whereas composite channels propagate as distinct 3+1D bulk particles matching relativistic dispersion: stable massless spin-1 photon $J_0$ (`v_z = 0.9613` vs. `0.9600`, `r = 0.9990` Coulomb `1/r`), stable massive charged spin-1/2 fermion $:\!\phi\psi\!:$ (`v_z = 0.7747`, `r = 0.9915` in $k_z$), and spin-0 boson $:\!\phi^2\!:$ (`v_z = 0.9607` vs. `0.9602`). Repulsive load-evening pairing dynamically generates $M / \Lambda_{\mathrm{UV}} = 0.0073$ on Level 3 and keeps photon and gluon Meissner masses at `0.000000` while giving massive `W, Z` bosons with $M_W^2/M_Z^2 = 5/8 = \cos^2\theta_W$ and custodial $\rho = 1.000000$.

**2b · Emergent consensus universe and approximate de Sitter patch.** Seven observers on Levels 3 and 4 recover **42/42** masked consultation thresholds and **7/7** withheld `X` counts, satisfy the Hahn–Banach 4D norm-dimension bound (`+52` on L3, `+116` on L4), and embed with **zero causal-order violations** into positively curved 4D spacetime ($\mathbb{R} \times S^3$ / global $dS_4$) while excluding flat `2+1D` and flat `3+1D`. Inside-out ball inversion succeeds on `256/256` (L3) and `1,008/1,008` (L4) eligible origins. Return-pair observer clicks (`N = 200,000` draws) reconstruct the `3+1D` de Sitter static patch with exact `(-, +, +, +, +)` ambient signature and `rank = 3` spatial Gram matrix, and observer `0`'s Level 3 patch correlation records obey the cosmological horizon perimeter area law (`r = 0.9954`, peaking at $\theta = \pi/2$) and modular first law $\delta S_A / \delta\langle K_A \rangle \to 1.0$ with strictly positive relative entropy.

## Summary of deposited studies

| Study | Sphere levels | Key measured reading | Control outcome | Directory |
| :--- | :--- | :--- | :--- | :--- |
| Spin-1/2 Dirac spectrum | L1–L4 (`80–5,120`) | `0.99982 (×2), 1.99951 (×4), 2.99914 (×6), 3.99865 (×8)` | No spin connection & `v5` `15/16` both shatter multiplets | [research/dirac/](research/dirac/README.md) |
| 3+1D normal-translation decoding | L2–L3 (`320–1,280`) | `J_0` Coulomb `r = 0.9990`; `:\phi\psi:` `k_z` `r = 0.9915` | `m=2` Yukawa gap; bare `ψ` flat; `e^{-iLH^3}` kills `V_3` | [research/holography/](research/holography/README.md) |
| Dynamical mass & EW Meissner | L1–L3 (`80–1,280`) | `κ_c ≈ 1.07`, `M/Λ = 0.0073`; `M_γ = M_g = 0`, `M_W²/M_Z² = 0.625` | Symmetric `μ ≤ μ_c` gives `M = 0` and massless `W, Z` | [research/mass/](research/mass/README.md) |
| Oriented 3-family splitting | L2–L3 mouths | `3` distinct tilt rates, `min_gap = 0.102`, `J_CP ≠ 0` | Simultaneous & palindromic give `2` rates and `J_CP = 0` | [research/families/](research/families/README.md) |
| Cyclic plaquette deconfinement | L2 9-cell patch | `P(d ≥ 3)` rises `8.0×–13.5×`; neutral radiation `ΔE_hex = 2.71` | `v5` acyclic tree trapped (`P(d ≥ 3) = 0.021`, zero radiation) | [research/plaquettes/](research/plaquettes/README.md) |
| Gauge group forcing | L1–L4 + 32-dim CAR | Click rank `12`, `0.0` cross-leak, `A_5=60`, `2I=120`, `Z_6` err `4.8e-15` | `0.05` off-block leaks; bad `Y` breaks `Z_6` (`err = 2.0`) | [research/gauge_forcing/](research/gauge_forcing/README.md) |
| 2+1D clicks & 3+1D bulk particles | L3 (`1,280`) | Click `c = 1.0000`, `5.15×` focus; 3+1D photon `v_z = 0.961`, fermion `0.775` | Bare 2+1D `ψ` has `v_z = 0`; `v5` `15/16` focus drops to `0.13×` | [research/continuum_records/](research/continuum_records/README.md) |
| Consensus causal set & curved 4D | L1–L4 (`80–5,120`) | 6-schedule confluence, `42/42` masked, HB `+116`, `0`-viol curved 4D `S^3/dS_4` | Flat `2+1D` & flat `3+1D` fail (`margin = -0.25`); global flat RMS `5×` worse | [research/causal_set/](research/causal_set/README.md) |
| Observer de Sitter reconstruction | L1–L4 (`80–5,120`) | `100%` inside-out, `(-,+,+,+,+)` static patch, horizon `r = 0.9954`, `δS/δK → 1` | 2D probes rank `2`, decohered err `0.94`, thermal volume law `r = 0` | [research/desitter_observer/](research/desitter_observer/README.md) |

## Reproduction

```sh
python -m model.candidate_laws.reciprocal_seam_v6.evaluate_law --check
python -m pytest -q model/candidate_laws/reciprocal_seam_v6
```

## Directory layout

| Place | Content |
| :--- | :--- |
| [SPEC.md](SPEC.md), [candidate.py](candidate.py), [geometry.py](geometry.py) | Formal rule, registration parameters, and Voronoi $\mathrm{Spin}(2)$ sphere carrier |
| [assessment.json](assessment.json), [EVALUATION.json](EVALUATION.json), [SCORECARD.md](SCORECARD.md), [evaluate_law.py](evaluate_law.py) | Local assessment, live check runner, and generated scorecard |
| [research/](research/README.md) | Nine runnable Level 1–4 studies with controls and JSON receipts |
| [openwave/](openwave/README.md) | Working OpenWave reviews, choice ledger ([DESIGN.md](openwave/DESIGN.md)), and row blockers |
| [test_v6.py](test_v6.py) | Automated verification of carrier checks, observer-record pillars, controls, and receipts |
