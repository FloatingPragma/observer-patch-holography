# Early matter and the microwave sky

## What made up the early universe?

In flat ΛCDM, radiation dominated well before the microwave light escaped. Radiation includes photons and fast neutrinos. It thins out faster than matter as the universe expands. Planck’s fitted history gives equal matter and radiation at redshift **3,402 ± 26** and last scattering at **1,089.92 ± 0.25**. At last scattering, an interpolation from those inputs gives about **24% radiation**, **12% ordinary matter**, and **64% other matter**, almost all of it cold dark matter. The two fitted matter densities are Ωᵦh² = **0.02237 ± 0.00015** and Ω꜀h² = **0.1200 ± 0.0012**. The cold-dark-matter density is about **5.36 times** the ordinary-matter density. [Planck Table 2](https://arxiv.org/html/1807.06209v4#S3.T2)

![Radiation dominates early. Matter takes over before the microwave light escapes. Dark energy dominates today.](early_universe_components.png)

The curves use an effective radiation term proportional to (1+z)⁴, normalized at Planck’s matter-radiation equality, and a matter term proportional to (1+z)³. The small late-time massive-neutrino component is included with non-baryonic matter. The plot ends its early range after electron–positron annihilation and approximates detailed neutrino evolution. It describes density fractions, with the total energy at each epoch as denominator. [Inputs, computed values and scope](early_universe.json)

On the Level 202 radius-7,904 run, the centre learned **91,149,110** origin labels. Separate paired charge measurements at those addresses read **3,908,637** formed weak halves of charge −e, **3,908,648** neutral halves, and **39,071,044** retained +e/3 singles. Among reached addresses the formed share is **8.576%**. Among unreached reporting addresses it is **7.878%**. The difference resolves a coverage effect in one preparation. These counts measure charge and occupancy. A CDM density comparison requires weighted masses, the same region’s proper volume, and evidence that the proposed sector gravitates and clusters like cold matter. A neutral branch alone leaves those three comparisons open. [Release and observer digest](early_universe.json) · [Joined charge record and controls](defects.md)

## What the first minutes made

Light-element formation probes the hot first few minutes. In the standard calculation, neutron–proton freeze-out and the subsequent rates of nuclear reactions predict the light-element mixture in a radiation-dominated universe. Observers infer the mixture from spectra of gas with little stellar processing. [Measured deuterium reaction rate and BBN calculation](https://www.nature.com/articles/s41586-020-2878-4)

| Comparison | Inferred from spectra | Planck baseline BBN calculation |
| --- | ---: | ---: |
| Deuterium nuclei per 100,000 hydrogen nuclei | 2.527 ± 0.030 | 2.585 ± 0.027 |
| Helium-4 fraction of ordinary matter by mass | 24.58% ± 0.13 percentage points | About 24.54% |

![Separate scales compare measured deuterium and helium with the Planck baseline BBN calculation.](early_universe_abundances.png)

The baseline calculation uses the baryon density inferred by Planck. Theoretical uncertainty includes the adopted nuclear rates. Later rate calculations give different deuterium predictions. A Level 202 comparison needs independently identified nuclei, measured reaction rates, and a thermal and proper-time history that fixes how long those reactions act. The archived electric detector distinguishes sharp charges and weak labels. It supplies no isotope-sensitive outcomes. [Deuterium spectra](https://arxiv.org/abs/1710.11129) · [Helium spectra](https://arxiv.org/abs/2601.22238) · [Planck BBN settings and helium mass convention](https://arxiv.org/html/1807.06209v4#S2.SS2) · [Nuclear-rate comparison](https://arxiv.org/abs/2104.11148)

## What would it take to compare a microwave sky?

![Planck temperature measurement bins and the released flat ΛCDM curve show several acoustic peaks. Five dots for the conditional OPH tilt lie close to that curve.](early_universe_cmb.png)

The standard model line and the measurement points come from the Planck temperature release, plotted at its 83 bin centres with the published bin errors. The mean temperature is **2.72548 ± 0.00057 K**. Acoustic peaks in the *variation* across the sky give a sharper comparison than the mean alone. In the standard history, sound waves in the photon–baryon plasma make the peaks. As the gas recombines, photons can travel much further. The coupling, last-scattering thickness, projection into sky angles and lensing determine the temperature and polarization patterns observers compare. [Planck spectra](https://arxiv.org/abs/1907.12875) · [NASA/IPAC Planck data](https://irsa.ipac.caltech.edu/data/Planck/release_3/ancillary-data/cosmoparams/) · [Mean temperature](https://arxiv.org/abs/0911.1955) · [ACT spectra](https://arxiv.org/abs/2503.14452)

The open diamonds show five peak predictions from a separate conditional OPH calculation. The edge-center formula predicts the primordial tilt **0.9660215** from its calibrated input. Inserting only that tilt into the same Planck background and standard lensed CAMB transfer, with the primordial amplitude supplied, changes the selected temperature peak heights by at most **0.125 of a quoted bin error** relative to the fixed Planck-tilt control. That test compares two specific inputs to the same transfer. In ACT DR6’s separate joint flat-ΛCDM posterior, **0.612%** of its weighted samples lie at or below the OPH tilt. This is a posterior position under that likelihood and priors. The reuse of Planck observations and transfer physics limits the comparison to that conditional model. [Source-tilt comparison and replay](../../../../code/cosmology/tilt_posterior/README.md) · [Measured peak comparisons](../../../../code/cosmology/tilt_posterior/planck_peaks.json)

In the native archive, the centre’s six sectors vary by **0.00009254 in units of mean initial load** in the last arrival band. An exposure-preserving shuffle gives **0.00014635** as the square root of the expected squared variation. Those measurements answer a question about who sent what from each sector on the native address chart. The CMB instruments instead compare temperature and polarization at calibrated sky angles. The native path to those spectra needs three links:

1. Identify the same scalar density or curvature perturbation in the record algebra and measure its scale dependence and amplitude.
2. Establish the photon, charged-matter and ionization response and its clocked transfer. An optical response derived from those measured inputs would also satisfy this step.
3. Predict a withheld temperature or polarization comparison, with the same angular convention and instrument window as the data. Include the joint covariance to test the full TT, TE and EE pattern.

The primary temperature release, model parameters, native record digests and conditional peak controls are bound in [early_universe.json](early_universe.json). From this directory run `python3 -B early_universe.py` with NumPy and Matplotlib to regenerate the three figures and the joint comparison receipt.
