# OpenWave working review: particles (OW-01 to OW-18)

[OpenWave overview](../README.md) · [Choice ledger](../DESIGN.md) · [Fields and gravity](FIELDS.md) · [Scorecard](../../SCORECARD.md)

Every grade below reflects only evidence computed directly on `reciprocal_seam_v6`. No `v5` result is carried over by ancestry, and every expected upstream mark is `🚧` until unified interacting runs and A6 audits complete.

## OW-01 Charge quantization

Local charge balance on the five-mode code uses declared third-integer entries of $Q = T_3 + Y$ and exact `l = 0` Ward conservation (`8.34e-28` on Level 3 in [holography](../../research/holography/README.md)). Exclusion of separated half-charged excitations through splitting and reunion on interacting dynamics is untested.

## OW-02 Electron rest energy

Self-consistent Fock pairing from repulsive load-evening $+\mu_0(\hat n_x - \bar n)^2$ generates a small composite mass ratio $M/\Lambda_{\mathrm{UV}} = 0.00734$ on Level 3 ([mass](../../research/mass/README.md)). Anchoring a localized state dynamically at `511 keV` and verifying a held-out physical prediction plus two-copy additivity are untested.

## OW-03 de Broglie clock

Parity-paired massive Dirac modes carry relativistic energy $E = \sqrt{E_k^2 + M^2}$, which sets a Compton rest frequency in the spectral description. An internally initiated, frequency-rigid oscillation recorded on an observer's own clock without supplied phase driving is untested.

## OW-04 Particle stability

On the Level 2 nine-cell cyclic patch, charged pairs propagate across the patch under Branch 1 weak coupling and Branch 2 global `U(1)` ([plaquettes](../../research/plaquettes/README.md)). Long-duration persistence of a localized interacting particle on an open moving exterior has not been tested on `v6` (`v5` closed-pair persistence does not transfer by ancestry).

## OW-05 Magnetic moment

Curved-sphere spin-1/2 Dirac transport ([dirac](../../research/dirac/README.md)) and cyclic magnetic plaquettes ([plaquettes](../../research/plaquettes/README.md)) supply the separate spinor and magnetic ingredients. Measuring dipole precession in a static magnetic field to test $g \approx 2$ on observer records is untested.

## OW-06 Angular momentum

The Voronoi $\mathrm{Spin}(2)$ Wilson–Dirac Hamiltonian reproduces continuum `S^2` half-integer angular-momentum multiplets `j = 1/2 (×2), 3/2 (×4), 5/2 (×6), 7/2 (×8)` to `0.018%` on Level 4 while the zero-spin-connection control fails ([dirac](../../research/dirac/README.md)). Operational `ℏ/2` angular-momentum transfer along three independent axes on an interacting state is untested.

## OW-07 Spin-half statistics

Exact `SU(2)` frame transport produces $\mathrm{Spin}(2)$ double-cover holonomies matching Gauss–Bonnet to `5.51e-14` across all dual faces on Levels 1–4 ([dirac](../../research/dirac/README.md)). Measuring `360°` sign inversion and `720°` return directly through interferometric observer records is untested.

## OW-08 Antimatter and annihilation

The Dirac sea of $H_D$ has symmetric positive- and negative-energy charge-conjugate branches (`E_p > 0, E_h < 0`), and `J_0` particle-hole transitions couple pairs to neutral excitations ([holography](../../research/holography/README.md)). Dynamic pair annihilation into neutral radiation with full charge and energy accounting is untested.

## OW-09 Neutrinos

The fifth mode of $\mathbb{C}^3 \oplus \mathbb{C}^2$ carries electric charge $Q = 0$ and remains neutral under the unbroken `U(1)_em` generator after electroweak symmetry breaking ([mass](../../research/mass/README.md)). Linking neutral states to a timed weak decay and bounding their mass on observer records is untested.

## OW-10 Neutrino oscillations

The static Hermitian cell-internal oriented-mouth operator $H_{\mathrm{mouth}}$ (`λ_cyc = 1.0`) is invariant under cyclic relabeling (`3.14e-16`), splits `320/320` Level 2 cells into three distinct tilt rates, and generates a parity-odd Jarlskog CP invariant (`J_CP = ±0.036921` on equilateral cells) where symmetric and T-even controls give `J_CP = 0` ([combined](../../research/combined/README.md), [families](../../research/families/README.md)). Deriving quantitative PMNS mixing angles and conversion oscillations on propagating states is untested.

## OW-11 Lepton mass spectrum

The static Hermitian mouth operator $H_{\mathrm{mouth}}$ (`λ_cyc = 1.0`) lifts the two-rate degeneracy of `prop:cyclic` across all `320/320` cells of Level 2 without breaking `SU(3)` color or spatial `SO(3)` ([combined](../../research/combined/README.md), [families](../../research/families/README.md)). Predicting quantitative `e, μ, τ` rest-mass ratios from full-sphere dynamics is untested.

## OW-12 Quarks

The triplet subspace $\mathbb{C}^3$ of the five-mode code carries declared color and fractional hypercharge, and its gluon Meissner mass vanishes after electroweak breaking ([mass](../../research/mass/README.md)). Deriving fractional charge confinement and quark-level scattering from interacting dynamics is untested.

## OW-13 Baryons bound state

At the unified coupling `g_0 = 1.0`, exact two-cell `SU(3)_c` seam flux binds color-singlet baryons (`binding = +0.3603`, singlet-over-nonsinglet gap `2.1893`, exact `SU(3)` invariance `0.0`), whereas load-evening alone unbinds baryons (`-3.0949`), and the pure-fermionic three-color spin-1/2 baryon $\varepsilon_{rgb}(\psi_r^T C \psi_g)\psi_b$ decodes a continuous 3+1D bulk spectrum (`7.23×` spectral broadening, `99.9996%` weight above `3 E_0`, zero auxiliary scalar) ([combined](../../research/combined/README.md)). Simulating multi-plaquette `SU(3)` proton and neutron binding under physical separation on a larger sphere is untested.

## OW-14 Baryons mass ordering and charge profile

No baryon charge-profile or proton-neutron mass-ordering calculation exists on `reciprocal_seam_v6`.

## OW-15 Baryons exact masses

No nucleon rest-mass calculation in MeV exists on `reciprocal_seam_v6`.

## OW-16 Deuteron

No two-baryon bound-state or quadrupole-moment simulation exists on `reciprocal_seam_v6`.

## OW-17 Nuclear structure

No multi-nucleon spectrum or halo-timing calculation exists on `reciprocal_seam_v6`.

## OW-18 Mesons

The composite pseudoscalar/scalar channel of load-evening Fock pairing (`M_H = 2M` in large-$N_f$ Gross–Neveu) has not been simulated dynamically as distinct pion and kaon states with decay products on `reciprocal_seam_v6`.
