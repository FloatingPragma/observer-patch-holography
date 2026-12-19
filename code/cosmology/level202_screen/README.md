# The level-202 screen and the galaxy clocks

The [Level 202 ΛCDM comparison](BAO_LCDM.md) uses published DESI distance ratios, their covariance and the improved high-redshift forest block. It includes a present-day structure-growth comparison and records which matter and calibration inputs are shared.

The hypothesis is that our Universe runs on the level-202 sphere of premise A1. Each of its $20\cdot4^{202}$ cells carries the calibrated area $P_\star\ell_P^2$ with $P_\star=1.6309682414$, so the screen has the area $A_{202}=20\cdot4^{202}P_\star\ell_P^2$, or $3.52057\times10^{53}$ m². With the premise that this area is the horizon a late observer reads, the round horizon relation of the vacuum case gives the radius $R=\sqrt{A_{202}/4\pi}$, the vacuum term $\Lambda=3/R^2=12\pi/A_{202}$ of that observer's effective description with $\Lambda\ell_P^2=2.79729\times10^{-122}$, and the vacuum rate $H_\Lambda=c/R$ of 55.2674 km/s/Mpc. Levels 201 and 203 give 110.535 and 27.634 km/s/Mpc. The cell-area calibration and the horizon identification are premises of these values. [Screen values](discrete_spherical_refinement.py)

Quasar time delays, maser disks and a gravitational-wave siren give separate checks of the fixed integer. At higher precision the local distance network and supernova shape exclude the predicted vacuum rate on the flat dust-plus-vacuum background. [Level checks, including the incompatible measurement](LEVEL_CHECKS.md)

## Galaxy clocks

In a flat background of dust and constant vacuum, the lowest-redshift DESI galaxy clock fixes the matter contribution. Passing the resulting age curve through the 53 small redshift bins retained in the published spectral fit predicts readings of 106.52 and 125.96 km/s/Mpc in the other two windows. Measured minus predicted is +12.93 ± 6.51 and −17.68 ± 12.43. A three-bin fit gives chi-squared 6.46 with two degrees of freedom; the point-at-median approximation gives 8.20. The calibrated background, one effective reconstruction of these readings, has $H_0=69.36$ km/s/Mpc and starts to accelerate at redshift 0.515. Over ten Julian years the spectral lines of a comoving absorber drift by the velocity equivalent of +1.22 cm/s at redshift 1 and −7.67 cm/s at redshift 4. [Loubser, Figure 5 and measurement covariance](https://arxiv.org/html/2511.02730v1#S3.SS3) · [Window calculation](runtime/level202_chronometer_windows.json) · [Point approximation](runtime/level202_chronometers.json)

The retained-bin reconstruction assumes a common linear stellar-age response and holds the data selection, rejected sub-bins and covariance fixed. An unweighted continuous fit of the retained points reproduces all three printed Figure 5 slopes. The receipt also compares the level-202 amplitude with the flat DESI DR2 BAO+CMB chain, whose mean lies 4.28 posterior standard deviations above it. It reads the pulse periods in observer zero's simulated survey as well. Every measured pulse shift there lies below the astronomical fit range, so a galaxy-clock rate inside the simulation needs spectroscopic redshifts and independently calibrated ages from one comoving population. [Observer zero's timestamp records](../screen_coherence/level202_distance_redshift.json)

The [cosmological vacuum and structure formation paper](../../../cosmology/oph_cosmological_vacuum_and_structure_formation.tex) shows the [window figure](runtime/level202_chronometer_windows.png) and quotes these forecasts.

## Reproduction

From the repository root:

```sh
pkg=code/cosmology/level202_screen
python "$pkg/discrete_spherical_refinement.py"
python "$pkg/level202_chronometers.py" > "$pkg/runtime/level202_chronometers.json"
python "$pkg/level202_chronometer_windows.py" > "$pkg/runtime/level202_chronometer_windows.json"
python "$pkg/level202_chronometer_figure.py" "$pkg/runtime/level202_chronometers.json" \
  /tmp/level202_chronometer_windows.png --windows "$pkg/runtime/level202_chronometer_windows.json"
python -m pytest -q "$pkg"
```

The option `--verify-figure 2511.02730v1.pdf` of the window calculation checks the source SHA-256, the retained points and the printed slopes with PyMuPDF. The figure bands vary the calibration by one total standard error at fixed vacuum rate.
