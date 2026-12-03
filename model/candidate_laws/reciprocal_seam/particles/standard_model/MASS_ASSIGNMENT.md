# What changes the mass readout of a bound cluster?

The [opened-cell and gateway experiment](REST_ENERGY_RELEASE.md) repeats the energy test after releasing held bonds, checks multiple energy equations and uses a matched receiver to check whether the charge carriers still arrive.

On all three guides the weak singlet pair **cost more to create and resisted acceleration less** than the weak triplet pair. The two preparations used the same vacant reference and carried the same electric charge, colour and stock count. A common energy-zero shift or chemical-potential term cannot reverse this comparison. It rules out a single free relativistic mass assignment based jointly on these creation-energy and momentum readouts on the guide. Binding still produces a large and reproducible hierarchy of guided inertia. [Observer records](mass-assignment.json) · [Earlier momentum interferometry](COMPOSITES.md)

![Creation-energy ratios stay near one while inertia rises across charged clusters. Both readings use the two-stock singlet as the electron anchor.](mass-assignment.png)

## What observers compared

- **Creation energy.** The simulated detector on the stationary preparation chooses a bond and jointly records a sharp occupancy contrast and the odd exchange projection. The vacant control gives zero in both channels. For a guide of length $L$, the comparison with that control gives $G=L(8\Pr[\text{contrast}]+\Pr[\text{odd}])$. The guide's translation symmetry makes every bond equivalent at zero momentum. We issued $2^{27}$ simulated replicas per preparation on each of 10-, 18- and 30-port guides. The raw receipt retains all four joint counts. Computing the swap projector on the prepared wave reproduces the generator expectation independently of the count sample.
- **Inertia.** A separate Ramsey comparison measures relative phases between the same tagged branch at zero momentum and at $K=\pm2\pi/L,\pm4\pi/L$. The inverse small-momentum curvature $I=[d^2E/dK^2(0)]^{-1}$ measures how much the energy changes under a small momentum assignment. The raw quadratures were checked by an independent phase-interval and labelled-stock calculation. The clock and ruler used here belong to the guide apparatus. [Quadrature and independent finite checks](INDEPENDENT_COMPOSITE_CHECK.md)
- **Relativistic closure.** If those two readings are $E(0)$ and the inertial mass on one relativistic clock and ruler, the shell $E(p)^2=G^2+c^2p^2$ requires $G=c^2 I$ after common unit conversion. The two weak pairs have opposite order in $G$ and $I$. This comparison also cancels any common shift $a+bN$, since both have $N=2$. The same obstruction holds on all three guides. [Mass shell and rest-frame equality in Lean](../../../../../Lean/Geometry/MassShellKinematics.lean#L70)

| Guide ports | Singlet minus triplet creation energy | Singlet minus triplet guided inertia |
|---|---:|---:|
| 10 | 0.9603 to 1.0225 | −2.00335 to −2.00320 |
| 18 | 0.9371 to 1.0490 | −2.00062 to −2.00013 |
| 30 | 0.9009 to 1.0874 | −2.00075 to −1.99940 |

The two interval families have joint coverage of at least 98% by union bound over the new bond acquisitions and previous momentum acquisitions. This accounts for detector sampling. The largest finite-spacing effect in the pair comparison is accounted for by the independent exact long-guide result $G_s-G_t=271/272$ and $I_s-I_t=-2$. A positive common calibration preserves both signs. [Exact pair bands](INDEPENDENT_COMPOSITE_CHECK.md) · [Seed, counts and bounds](mass-assignment.json)

### Predict a held-out detector reading

Calibrate the first nonzero momentum pair $\pm2\pi/L$, then predict the second pair $\pm4\pi/L$. Each relativistic hypothesis got its own fitted coefficient for each branch. The continuum relativistic formula passed **0/15** comparisons. The lattice variant uses the momentum $2\sin(K/2)$ and passed **6/15**, all triple or quartet bands. Their frequency shifts are small enough that the nonlinear square-root correction could not be distinguished from a cosine band at this precision. The one-parameter band $\Delta E=A(1-\cos K)$ passed **15/15**. In particular, the low-momentum ratio $\sqrt{G/I}$ on the 30-port guide would require mutually incompatible speed calibrations, about 4.00 for one stock, 0.749 for the singlet and 0.706 for the triplet. These numbers are compatibility checks in guide units. A propagation speed would be a separate observer measurement. [Training and held-out intervals](mass-assignment.json)

## Can an alternative rule give the lepton hierarchy?

We tried a common conversion from creation energy $G$, inertia $I$, binding energy $nG_1-G_n$ and a descriptive mixture $\sqrt{GI}$. Each rule used only one of the single, singlet pair or triplet pair as the 0.511 MeV/$c^2$ electron anchor. We also tried every ordered choice of second and third branch in the measured catalogue. This last comparison used both empirical targets to rank choices. Even after that selection, the smallest worst discrepancy was a factor of **5.04** on the 30-port guide. The assignment giving that score uses a triplet pair for the electron and two mixed quartets for the heavier leptons. Those have the wrong weak representations. The binding rule assigns zero by construction to a single stock. It cannot use that stock to set a nonzero electron mass. [All assignments, with and without the mixed branches](mass-assignment.json) · [Particle Data Group lepton masses](https://pdg.lbl.gov/2026/tables/rpp2026-sum-leptons.pdf)

Allowing an additional parameter does not rescue equal stock steps. For $M=C I^p$, fitting both electron and muon and then predicting the tau gives about **19.96 to 21.85 GeV/$c^2$** for the three consecutive single- or pair-anchor choices. For the complete symmetric family on the infinite uniform guide, put $I_n=\sinh(n\rho)/\sinh\rho$, $\cosh\rho=17$. At any fixed positive integer increment $s$,

$$
\frac{I_{n+2s} I_n}{I_{n+s}^2}
 = 1 - \left(\frac{\sinh(s\rho)}{\sinh((n+s)\rho)}\right)^2 .
$$

The right side is greater than $1-e^{-2\rho}$. After fitting the first mass jump, $0<p<\log(m_\mu/m_e)/\rho$. The fixed-step symmetric family therefore predicts a tau between 21.818 and 21.847 GeV/$c^2$ for every anchor and increment, versus 1.777 GeV/$c^2$. Unequal jumps can be closer. For example, assigning stock counts 1, 3, and 4 and fitting the first two masses predicts 1.519 GeV/$c^2$ for the tau. This illustrative fit misses by 14.5%, and the symmetric triple has weak isospin $3/2$ instead of $1/2$. [Analytic model](INDEPENDENT_COMPOSITE_CHECK.md) · [Fitted-power checks](mass-assignment.json)

### Mixed internal arrangements

A second solver enumerates all five subthreshold mixed bands in the three- and four-stock, one-lower sectors on each guide. It predicts each stationary frequency against the common vacant reference and samples both its absolute phase and the momentum shifts. All minima occur at zero momentum. On the 30-port guide the two mixed triples have gaps 17.4692 and 18.4682 and inertias near 1,121 and 1,055. The three mixed quartets have gaps 17.2633, 17.9696 and 18.6769 and inertias near 38,467, 36,890 and 35,403. The ten-port control applies literal swaps to full labelled site words and reproduces the band readings. The mixed triples have weak isospin $1/2$ with $Y=-3/2$. Neither of their readings gives the ordinary lepton doublet's $Y=-1/2$. A constituent of opposite hypercharge or a different physical background would require its own comparison. [Mixed-band replay](mixed_cluster_spectra.py) · [Absolute and relative phase records](mixed_cluster_spectra.json)

## Which changes can affect the reader?

| What changes | What the observers would compare |
|---|---|
| Internal weak arrangement | Singlet versus triplet changes the rate of odd exchange clicks. It also changes the momentum phase. Here the readouts change in opposite directions at fixed stock count and charge. |
| Seam contrast and exchange strength | In a declared change of the prepared guide, halving the contrast from 8 to 4 changes the predicted single gap from 16 to 8 and leaves its inertia near one. The symmetric triple's inertia changes from 1,155 to 323. Doubling the exchange rate at fixed contrast leaves the single gap at 16 and halves its inertia. The finite-guide predictions agree with the long-guide calculation. |
| Reference and environment | A common offset per stock cancels for the two pairs. A background of occupied stocks can change which boundaries and exchange channels are available. That changes the measured excitation energy or dispersion itself. Changing the common clock or ruler rescales all readings and leaves the pair-order conflict intact. |
| Detection and selection | The receiver's coupling, occupancy veto, exposure and range can change which part of a prepared wave is detected. Compare known tagged singles, pairs and blank controls over the same routes. A dark detector constrains a proposed excitation only when that channel's efficiency is measured. |

The observed hierarchy is a measure of motion through a particular repair guide. A candidate free mass needs the same excitation to appear on a common physical reference with independently calibrated observer clocks, momentum transfer and consistent rest and recoil readings. The paired sign test identifies exactly which guide interpretation fails. It leaves other detector channels, dressings and supports open.

From the repository root:

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -m model.candidate_laws.reciprocal_seam.particles.standard_model.mixed_cluster_spectra --verify
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -m model.candidate_laws.reciprocal_seam.particles.standard_model.mass_assignment --verify
```
