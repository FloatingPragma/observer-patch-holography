# Can a different observation pick the same screen size?

At the fixed cell area, adjacent levels change the vacuum rate by a factor of two. Quasar time delays give a test independent of the radial acoustic distances and stellar ages used to pick Level 202. Applying the same test to a more precise local distance network exposes a disagreement.

## What the model fixes

For the uniform refinement, the number of cells is $20\,4^L$. Taking $L=202$, a calibrated proper area $P_\star\ell_P^2$ per cell and taking the complete screen area as the horizon that a late observer reads, with the round horizon relation of the vacuum case, gives
$$
 A_L=20\,4^L P_\star\ell_P^2,\qquad \Lambda_L=12\pi/A_L,\qquad H_{\Lambda,L}=c\sqrt{\Lambda_L/3}.
$$
At the stated calibration this yields $1.0708228\times10^{-52}\,\mathrm{m}^{-2}$ and $55.26745\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$. No measured vacuum rate enters this calculation. The original comparison used BAO and stellar ages to select the integer. The following retrospective checks leave the integer, cell area and horizon identification fixed. The latter identification is a physical premise of the model. If the proper area per cell can be divided by four on each refinement, every level gives the same total area and vacuum rate. [Level selection and unit calibration](../../../paper/tex_fragments/DISCRETE_SPHERICAL_CAPACITY.tex) · [Horizon calculation](discrete_spherical_refinement.py)

## Which integer do the measurements admit?

Use the flat dust-plus-constant-vacuum background, one effective reconstruction of the readings, on which $H_\Lambda=H_0\sqrt{1-\Omega_m}$. Level 201 predicts 110.535, Level 202 predicts 55.267 and Level 203 predicts 27.634 km/s/Mpc. Monotonicity tests **all** nonnegative integer levels. The following intervals use km/s/Mpc. The lens intervals are central posterior intervals under the collaboration's lens, kinematic and cosmological priors.

| Observer data and uncertainty construction | Vacuum-rate interval | Admitted levels |
|---|---:|---|
| Time delays of multiply imaged quasars, lensing analysis alone, central 95% | 48.64–78.73 | 202 |
| Same lens sample plus Pantheon+ supernova distances, central 95% | 52.94–65.48 | 202 |
| Same combination plus SLACS lens kinematics, central 95% | 55.14–66.37 | 202 |
| Water-maser disk distances and recession velocities, with Pantheon+ shape, joint Gaussian-summary enclosure of at least 95% | 53.13–67.77 | 202 |
| Binary-neutron-star signal GW170817, radio jet and host velocity, with that supernova shape, rectangle of reported marginal 68% ranges | 52.56–62.53 | 202 |
| Local Distance Network and Pantheon+ shape, same 95% enclosure as for masers | **56.70–63.30** | **None** |

The three quasar rows reuse the same lenses. Each uses 500,000 released, correlated MCMC draws, pairing matter fraction and expansion rate within each draw. The lens-only chain has a uniform matter-fraction prior of 0.05–0.5 and a uniform $H_0$ prior of 0–150. Its result is sensitive to how broadly matter density is allowed to vary. Rounded table limits enclose the computed endpoints. These are tests of where the fixed grid lies within the source analysis; they give no posterior probability to any integer on that grid. [TDCOSMO analysis](https://arxiv.org/abs/2506.03023) · [Pinned public posterior release](https://github.com/TDCOSMO/TDCOSMO2025_public/tree/d7f38db341f68be1df0d9ac1fc528c45113f94cf/chains_export)

For the other comparisons Pantheon+ supernovae alone supply $\Omega_m=0.334\pm0.018$. The maser analysis gives $H_0=73.9\pm3.0$, including its chosen peculiar-velocity model. The standard-siren analysis gives $70.3^{+5.3}_{-5.0}$, including the jet model for inclination. The maser and network enclosures each project two marginal 97.5% Gaussian-summary intervals through the monotone transformation. The union bound permits dependence. The siren row uses the published asymmetric marginal errors; its rectangle has no joint 95% interpretation. Several rows use the same supernova shape, and the distance network shares calibrators and some supernova data with other analyses. Treat each row individually. [Pantheon+ supernovae](https://arxiv.org/abs/2202.04077) · [Megamaser Cosmology Project](https://arxiv.org/abs/2001.09213) · [GW170817 radio and gravitational-wave measurement](https://doi.org/10.1038/s41550-019-0820-1)

The precise local network reports $H_0=73.50\pm0.81$. At its central value Level 202 requires $\Omega_m=0.43459$. At the Pantheon+ central shape it predicts $H_0=67.72$. The 95% summary enclosure excludes the fixed amplitude even though 202 is the closest integer. This is a falsifying comparison for the joint calibration and background at that tolerance. A different effective redshift or clock law would need an independent derivation and a held observational prediction. The tests give multiple empirical reasons to consider 202 and a concrete discrepancy to explain. They supply neither a unique law-internal selection of the integer nor evidence that OPH outperforms ΛCDM. [Local Distance Network](https://arxiv.org/abs/2510.23823) · [Numerical receipt](runtime/independent_levels.json)

Run the offline consistency check from the repository root. To repeat the original sample projection, use Python with NumPy and h5py. The second command downloads three files from the pinned public release to the named directory and verifies each SHA-256 before reading any samples.

```sh
python code/cosmology/level202_screen/independent_levels.py
python code/cosmology/level202_screen/independent_levels.py --chains /tmp/tdcosmo-level-check --download
```
