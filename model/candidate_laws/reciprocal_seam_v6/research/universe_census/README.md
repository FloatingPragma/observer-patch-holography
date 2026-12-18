# Small-sphere emergent 3+1D holographic particle census (Levels 1–4 → Level 202)

[Research overview](../README.md) · [Specification](../../SPEC.md) · [Script](run.py) · [Receipt](receipt.json)

**Questions tested:** `1 · Substrate`, `2a · Observer measurements and effective quantum fields`, `2b · Emergent consensus universe`.

## Methodology and decoding fixes

This study runs the small-sphere scaling methodology of `universes.floatingpragma.ai` across deposited Levels 1 through 4 (`80`, `320`, `1,280`, `5,120` cells) and projects horizon stability to the self-reference Level 202 sphere (`20·4^202` cells, `R_H = 1.67e61 l_P`, `Λ = 1.071e-52 m^-2`). It applies two decoding corrections so that observers report the **stable particles in the emergent 3+1D holographic spacetime** rather than bare 2+1D screen artifacts:

1. **Unfiltered 3+1D normal-translation decoding:** omits `v5`'s cubic $e^{-i L H^3}$ Gaussianizer (which suppresses finite-patch three-point vertices by up to `16,000×`) and tests conserved currents ($J_0$), dressed spin-1/2 fermions ($:\!\phi\psi\!:$), and purely fermionic three-color baryons ($\varepsilon_{rgb}(\psi_r^T C \psi_g)\psi_b$) against bare 2+1D single-cell controls ($v_z = 0$).
2. **Intrinsic spin-1/2 and gauge probes:** measures the gyromagnetic ratio `g` via exact quantized magnetic flux (`OW-05`), `360°` / `720°` interferometric click probabilities (`OW-07`), self-starting Zitterbewegung clocks (`OW-03`), `SU(3)` linear confinement and baryon binding (`OW-13`, `OW-22`), electroweak Meissner splitting (`OW-24`), and three-family splitting (`OW-10`, `OW-11`) identically across every candidate variant.

## Variant leaderboard (Levels 1–4)

| Variant | Unmodified cell? | 3D embed? | L4 low multiplets | `g`-factor (`Q_m=1`) | `360°`/`720°` click | 3+1D Coulomb `r` | 3f baryon bulk | 3-family cells (L2) | Stable 3+1D SM sectors | Report |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `V0` (`v5` baseline) | `True` | `False` | shattered (`×1`) | `0.0000` | `1.0` / `1.0` | free scalar only | none | `104/320` | `0` (scalar + Planck bernon) | [V0_v5_baseline.md](V0_v5_baseline.md) |
| `V1` (3D Voronoi `v6`) | `False` (`+C^2_spin`) | `True` | `SO(3)` err `0.000182` (`×8`) | `2.0` | `0.0` / `1.0` | `0.99899` | `6.016×` | `320/320` | `γ`, 3-gen `e/μ/τ/ν`, `p/n`, `W/Z`, `σ` | [V1_voronoi_unified.md](V1_voronoi_unified.md) |
| **`V2` (Zero-coord `D1b`)** | `False` (`+C^2_spin`) | **`False`** | **`SO(3)` err `1.9e-05` (`×8`)** | **`1.999833`** | **`0.0` / `1.0`** | **`0.99901`** | **`3.513×`** | **`320/320`** | **`γ`, 3-gen `e/μ/τ/ν`, `p/n`, `W/Z`, `σ`** | [V2_intrinsic_D1b.md](V2_intrinsic_D1b.md) |
| `V3` (Zero-coord flat `D1`) | `False` (`+C^2_spin`) | `False` | `SO(3)` err `0.00252` (`j=7/2` split) | `1.999704` | `0.0` / `1.0` | `0.99901` | `9.772×` | `320/320` | `γ`, 3-gen `e/μ/τ/ν`, `p/n`, `W/Z`, `σ` (icosahedral `j=7/2` split) | [V3_pure_combinatorial_D1.md](V3_pure_combinatorial_D1.md) |
| `V4` (Discrete walk `D4`) | `False` (`+C^2_spin`) | `False` | 2nd-order `×4, ×8` | untested | `0.0` / `1.0` (`D1` swap) | 2nd-order wave | untested | `320/320` | Spin-1/2 Bochner wave (`1:2.46:3.78`) | [V4_discrete_walk_D4.md](V4_discrete_walk_D4.md) |
| **`V5` (Unmodified raw `A`)** | **`True` (exact)** | **`False`** | `I_h` (`×4, ×5, ×3`; local cone) | **`2.0`** | **`3.8e-33` / `1.0`** | **`0.99962`** | **`13.267×`** | **`320/320`** | **`γ`, 3-gen 4-comp `e/μ/τ/ν`, `p/n`, `W/Z`, `σ`** | [V5_unmodified_fullerene_dirac.md](V5_unmodified_fullerene_dirac.md) |

## Key comparative findings

1. **Two co-leading zero-coordinate finalists (`V5` vs. `V2`):**
   - **`V5_unmodified_fullerene_dirac` (strictly unmodified carrier):** keeps OPH's exact 12-port icosahedral cell with zero added `C^2_spin`, zero spin connection `Omega_xy`, zero Wilson `r`, and zero Yamabe solve. Half-filled raw adjacency hopping `A` (`N/2 - 3` closed Dirac sea) yields `g = 2.0` on Level 4 (`2` exact Atiyah–Singer zero modes, spread `1.5e-17`), 3+1D Coulomb `r = 0.99962` (`χ/k ≈ 0.125`, exact 4-comp `1/8`, Ward leak `1.0e-27`), `13.267×` pure-fermion 3f baryon bulk broadening, `r_area = 0.99154`, `11.014×` antipodal focus, gravitational modular first law `δS/δ⟨K⟩ = 0.999148` (`1:2:3` linear), local honeycomb Berry phase `-π`, and local staggered-mass Zitterbewegung (`rel err = 0.00318`).
   - **`V2_intrinsic_D1b` (explicit zero-coordinate `Spin(2)`):** adds one local tangent-spinor bit `C^2_spin`, combinatorial `Spin(2)` seam transport, and one unweighted graph-Laplacian Yamabe solve. It achieves `0.002%` global `SO(3)` multiplets (`1×2, 2×4, 3×6, 4×8`) even on tiny spheres (`L = 1–4`) without pentagon valley-monopole splitting, `g = 1.999833`, exact `0.0` / `1.0` global `360°`/`720°` clicks, and per-cell chirality for `SU(2)_L`.
2. **Why `V3` splits `j = 7/2` while `V2` heals it:** pure unit weights (`V3`) concentrate all `4π` of Gauss–Bonnet curvature on the twelve pentagons (flat-faced icosahedron), splitting `j = 7/2` (`8 → 6 + 2`) across all levels (`3.969` vs. `4.113`). One unweighted graph-Laplacian Yamabe solve (`V2`, zero 3D coordinates) distributes curvature uniformly and restores `SO(3)` multiplets to `0.002%`.
3. **Why small-sphere stability differs from Level 202:** on Levels 1–4 (`a = 3.22` to `25.78 l_P`), dynamically light bulk particles (`M / Λ_UV = 0.00734`) have Compton wavelengths larger than the horizon (`Q(L) = 0.021` to `0.169`), whereas scaling `a(L) ∝ 2^L` to Level 202 puts them at `Q(202) ~ 10^59` deep inside the cosmological horizon. On `V5`, the 12 pentagons also recede to cosmic horizon separations on Level 202, leaving every local observer patch purely hexagonal and bipartite.
4. **Open gaps toward a quantitative Standard Model match:** chiral `SU(2)_L` staggered coupling on `V5` (or single-cell chirality on `V2`), dynamical derivation of the exponential `e : μ : τ` hierarchy and CKM/PMNS angles, multi-plaquette `SU(3)` nucleon masses in MeV, RG running of `α_em` and `sin^2 θ_W` from `3/8` toward Level 202, and interacting proper-area gravity backreaction (`G1–G6`).

## Reproduction

```sh
python -m model.candidate_laws.reciprocal_seam_v6.research.universe_census.run
```
