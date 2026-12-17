# What is compared with measured data

Three kinds of number appear here. A *calibration* is a measured value used as
input. A *comparison* uses data that were public when the value was computed. A
*frozen target* was fixed and timestamped before its data exist; those are in the
[frozen prediction ladder](FROZEN_PREDICTION_LADDER.md). Every value below is a
calibration or a comparison.

## Inputs

| Input | Value | Where it enters |
| --- | --- | --- |
| Number of splits | 202 | The band from galaxy distances and stellar ages, 39.03 to 90.97 km/s/Mpc for the rate of empty space, admits 202 only: 201 gives 110.53, 202 gives 55.27, 203 gives 27.63 |
| Area of one cell | 1.63097 Planck areas | Located with the measured electromagnetic coupling |
| Matter fraction | 0.3153 (Planck) | Expansion rate, age, start of acceleration |

## The cosmos from the size of the screen

The screen is read as the observers' de Sitter horizon. `python3 -m model cosmology`
recomputes the OPH column. Distances are given in standard deviations (σ).

| Quantity | OPH | Measured | Distance |
| --- | --- | --- | --- |
| Cosmological constant | 1.0708 × 10⁻⁵² m⁻² | Planck central value | 1.7% below |
| Vacuum density Ω_Λh² | 0.3054 | Microwave sky alone 0.3080 ± 0.0072 | 0.3 σ below |
| Vacuum density Ω_Λh² | 0.3054 | Microwave sky and DESI DR2 0.3241 ± 0.0043 | 4.3 σ below |
| Expansion rate | 66.79 km/s/Mpc | Planck 67.4 ± 0.5 | 1.2 σ below |
| Expansion rate | 66.79 km/s/Mpc | Distance ladder 73.04 ± 1.04 | 6.0 σ below |
| Age | 13.92 billion years | Follows from the rate and the matter fraction | |
| Equation of state of dark energy | −1 at every epoch | Same as a cosmological constant | |

The thirteen DESI DR2 distances score 66.0 with Planck's matter fraction and
sound ruler (Planck's own model 29.2). With the ruler left free both score 14.3.
DESI therefore asks for a stronger vacuum or a longer ruler.

## The early sky

The tilt n_s = 1 − P/48 = 0.96602, with P the cell area, assumes a supplied loss
rate per scale.

| Data set | Measured tilt | OPH distance |
| --- | --- | --- |
| Planck | 0.9649 ± 0.0042 | +0.3 σ |
| South Pole Telescope with Planck | 0.9636 ± 0.0035 | +0.7 σ |
| Atacama Cosmology Telescope with Planck | 0.9709 ± 0.0038 | −1.3 σ |
| The same with lensing and DESI | 0.9743 ± 0.0034 | −2.4 σ |

With one gain calibrated, the cross-power of temperature and polarization in 155
Planck bins scores 154.62 for this tilt and 154.64 for the standard reference:
the data do not tell them apart. Photon transport is the standard one.

## Galaxies without a new particle

Two composition rules and one fitted acceleration scale give flat rotation curves
and the baryonic Tully–Fisher relation. On 115 held-out galaxies of the SPARC
sample the total accelerations fit to 0.151 dex. The law overshoots six diffuse
dwarf galaxies, underpredicts six of seven lensing bins of bright galaxies, and
ten galaxies admit no common scale. [Dark-sector paper](../cosmology/oph_dark_matter_paper.pdf)

## The electromagnetic coupling

One equation ties the cell area to the coupling. Two declared maps give the
inverse coupling 136.99484 and 137.03566; measured is 137.03600. The second lies
2.5 parts per million low with a declared quark term. With measured hadronic data
in its place the value is 136.383 ± 0.016, which excludes the measured one. The
missing link is a reading of the coupling from the charge records themselves.
[Fine-structure paper](../extra/fine_structure_constant_derivation.pdf)

## Signals near the Planck scale

Two frozen targets give signals a speed that depends slightly on energy, with the cell
size as the scale: 4.3 × 10¹⁹ GeV. Gamma-ray timing reaches 6.9 × 10¹¹ GeV, far too coarse
to see it. The photon limit of the Pierre Auger Observatory lies 5.5 times below the
proposed effect in a source scenario with protons, and there is no limit in the scenario
without them. [Register entry](FROZEN_PREDICTION_LADDER.md#fz-11)

Details, plots and scripts: [public sky comparison](../code/cosmology/public_sky/README.md),
[tilt posterior](../code/cosmology/tilt_posterior/README.md),
[cosmology guide](../cosmology/README.md).
