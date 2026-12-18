# OpenWave working review: fields, forces, and cosmology (OW-19 to OW-31)

[OpenWave overview](../README.md) · [Choice ledger](../DESIGN.md) · [Particles](PARTICLES.md) · [Scorecard](../../SCORECARD.md)

Every grade below reflects only evidence computed directly on `reciprocal_seam_v6`. No `v5` result is carried over by ancestry, and every expected upstream mark is `🚧` until unified interacting runs and A6 audits complete.

## OW-19 Dark matter candidate

No neutral massive dark-matter particle or unfitted galactic excess-gravity profile has been computed on `reciprocal_seam_v6`.

## OW-20 Electric force

Per-observer normal-translation decoding of the conserved bilinear current $J_0 = :\!\psi^\dagger\psi\!:$ on Levels 2 and 3 yields static susceptibility $\chi_{J_0}(\ell)/k_\ell \approx 0.0615$ (continuum `1/16 = 0.0625`) and an induced real-space potential correlating with 3+1D Coulomb `1/r` at `r = 0.9990` (L2) and `r = 0.9985` (L3), contrasted with `r = 0.933` for 2D logarithmic scaling and a gapped `m = 2` Yukawa control ([holography](../../research/holography/README.md)). Measuring static work between charges at withheld distances with independent rulers and unfitted coupling strength is untested.

## OW-21 Lorentz covariance

On `V5-Minimal`, emergent honeycomb Dirac modes preserve invariant mass $\sqrt{E^2 - v_F^2 q^2}$ across $v/c \in [0, 0.88]$ and follow relativistic clock dilation $M/\gamma$ within `0.003%` at `β = 0.3` and `0.082%` at `β = 0.6` ([sm_gravity_closure](../../research/sm_gravity_closure/README.md)). Comparing boosted bound-state rulers and electromagnetic fields across physical moving observer patches is untested.

## OW-22 Strong force confinement

At the unified bare coupling `g_0 = 1.0`, exact Gauss-law `SU(3)_c` seam flux produces a linear confining potential $V(d) = \frac{2}{3} g_0^2 d$ (`r = 1.0000`) and singlet-over-octet gap `3.0`, whereas the local color Casimir alternative `M1` yields zero far string tension; at the same `g_0 = 1.0`, `sin^2 θ_W = 3/8` sets `e = 0.6124` (`β_em = 2.667`), keeping compact `U(1)_em` in the deconfined weak-coupling window (`<cos Φ_em> = 0.782` on the `1,260`-dim Level 2 pentagon, with `50/50` flux splitting and `8.0×–13.5×` deconfinement over `v5`'s tree) ([combined](../../research/combined/README.md), [plaquettes](../../research/plaquettes/README.md)). Measuring multi-plaquette non-Abelian `SU(3)` color separation work and physical string tension in GeV/fm against a screened control on a larger sphere is untested.

## OW-23 Running coupling

Omitting the cubic Gaussianizer preserves finite-patch connected three-point vertices ([holography](../../research/holography/README.md)), direct non-perturbative `V5` Level 3 vacuum polarization $\chi_{J_0}(\ell)/k_\ell$ yields monotone Uehling running `α(k)/α(IR) = 1.000 → 1.105` across `l = 2..8`, and 1-loop RG tracks OPH's native $\sin^2\theta_W = 3/8$ from UV toward `M_Z` ([sm_gravity_closure](../../research/sm_gravity_closure/README.md)). Measuring non-Abelian `SU(3)` asymptotic freedom directly across interacting collider scales is untested.

## OW-24 Weak force muon decay

Electroweak Meissner analysis on $\mathbb{C}^3 \oplus \mathbb{C}^2$ keeps photon and gluon massless (`0.000000`) while generating massive `W` and `Z` bosons with $M_W^2 / M_Z^2 = 5/8 = \cos^2\theta_W$ and custodial $\rho = 1.000000$ ([mass](../../research/mass/README.md)). Simulating real-time muon decay with timed lifetimes and coincident charged and neutral products is untested.

## OW-25 Weak force beta decay

The broken split-doublet control gives positive $\Delta\rho = +0.0718$ with zero photon and gluon mass ([mass](../../research/mass/README.md)), and on `V5-Minimal`'s chiral valley $K'$ ($\Lambda^{\mathrm{even}} = \mathbf{16}_L$, all four gauge anomalies `< 1e-15`), real-time weak decay produces coincident charged `e^-` and neutral `Q = 0` products (`P = 0.9956`) with maximal parity-violating asymmetry `A_PV = -0.5333` (`⟨cos θ⟩ = -0.3778` vs. `0.0000` for the vector-like control, [sm_gravity_closure](../../research/sm_gravity_closure/README.md)). Simulating interacting `n → p + e^- + ν̄_e` decay on a full sphere is untested.

## OW-26 Gravity Newton limit

Observer caps on Level 2 `V5` and `D1b` satisfy the modular first law (`δS/δ⟨K⟩ = 0.9991`), exact `1 : 2 : 3` linear source scaling, regional energy-momentum continuity (`G3`, residual `3.80e-8`), exact quark-lepton equivalence (`η_EP = 0.0`, `0.088%` seam-vs-site shape spread), and full-rank `10/10` boosted-observer Einstein-tensor recovery (`N = 200k` shot RMS `0.0055`, [sm_gravity_closure](../../research/sm_gravity_closure/README.md), [gen4_search](../../research/gen4_search/README.md)). Free radar tracking of a released probe and an unfitted calibration of Newton's constant `G` are untested.

## OW-27 Gravity local metric phenomena

The weak-field Schwarzschild metric implied by fixed-volume area deficit (`G4`) and ten-observer Einstein recovery (`G5`) gives `2×` GR null light bending (`4 G M / b`, `GR/Newton = 2.007–2.030`) and gravitational clock redshift `z ≈ G M / b` ([sm_gravity_closure](../../research/sm_gravity_closure/README.md)). Measuring optical bending and clock delay directly on interacting collider wavepackets is untested.

## OW-28 Cosmology

Level 202 screen cosmology calculations in [cosmology.py](../../../../cosmology.py) supply a screen-size hypothesis shared across OPH carriers, with no independent horizon or acceleration measurement derived from `reciprocal_seam_v6` dynamics.

## OW-29 EM waves

On Levels 2 and 3, the conserved current $J_0$ matches the 3+1D massless Maxwell $E_z|_{z=0}$ cumulative spectral integral within `0.7%` at `l = 2` ([holography](../../research/holography/README.md)), and on the Level 2 two-plaquette patch, neutral magnetic flux radiates coherently across the shared seam (`peak ΔE_hex = 2.709` at `β = 6.0` vs. `0.000` at `β = 0.0`, [plaquettes](../../research/plaquettes/README.md)). Timing a transverse electromagnetic wave between separated receivers against an independent speed limit is untested.

## OW-30 Quantum wave equation

Decoding the composite spin-1/2 operator $\mathcal{O}_\Psi = :\!\phi\psi\!:$ at `M = 2.0` on Level 3 yields zero spectral weight below threshold `q = 2.0` and linear growth in $k_z = \sqrt{q^2 - M^2}$ above threshold (`r = 0.9915` at `j = 3/2`, slope `dI/dk_z = 0.01973` vs. `1/(16π) = 0.01989`), whereas the bare single-cell fermion stays flat with zero `k_z` continuum ([holography](../../research/holography/README.md)). Measuring relativistic wave-packet dispersion on interacting observer records with an independent clock is untested.

## OW-31 Orbital quantization

Solving the 3D radial bound spectrum in `V5` Level 3's measured Uehling-corrected holographic Coulomb potential resolves `1s`, `2s`, `2p`, `3s`, `3p`, `3d` orbitals (Uehling `2s - 2p = -0.00693`) with held-out Balmer spacing ratio `0.1750` vs. `0.1766` for the `-1/r` grid control and `0.1852` exact Hydrogen ([sm_gravity_closure](../../research/sm_gravity_closure/README.md)). Resolving bound orbitals directly on an interacting many-body collider run is untested.
