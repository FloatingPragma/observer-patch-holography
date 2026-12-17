# Two conditional predictions against public sky data

What can a receiver compare? Planck reports how temperature and polarization vary with angle. The Dark Energy Spectroscopic Instrument (DESI) reports distances in units of an acoustic ruler from pair angles and redshifts. The conditional Observer Patch Holography (OPH) formulas can be compared with those measurements by supplying standard radiation transport and distance conversion. The [Level 202 records](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/model/candidate_laws/reciprocal_seam/cosmology/public_pairs/README.md) independently measure paired charge changes. No conversion of those changes into sky temperature enters the calculation.

[Compare the three fits in the Atlas](https://floatingpragma.ai/experiments/reciprocal-seam-history.html#shared-area) · [Results and numerical checks](results.json) · [CMB paper](../../../cosmology/oph_cosmology_finite_source_cmb_program.pdf) · [Inflation paper](../../../cosmology/oph_inflation_without_inflaton_observer_screen_synchronization.pdf)

## Can the measured auto-powers predict the signed cross-power?

[Planck Plik-lite](../cold_acoustic_polarization/provenance.json) supplies 155 complete bins per channel over multipoles 100–1494. TT is temperature power, EE is even-parity linear polarization power, and TE compares their signs. We use the full foreground-marginalized covariance and the [two archived CAMB templates](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/model/candidate_laws/reciprocal_seam/cosmology/late-sky-comparison.json), undoing their plotting gains before comparison. Both use the same standard background, primordial amplitude, recombination and radiation transfer. Only the scalar tilt changes.

| Template | Fixed joint χ², 465 entries | Gain from TT and EE | Conditional TE χ², 155 entries |
| --- | ---: | ---: | ---: |
| Reference, 0.9649 | 445.0595 | 0.999337 ± 0.001776 | 154.6405 |
| OPH tilt, 0.966021496 | 445.1949 | 0.999263 ± 0.001776 | 154.6173 |

![Measured Planck TE and predictions after calibrating on TT and EE](figures/planck-cross.png)

For auto-power data A, cross data B and templates a,b, take g = (aᵀCₐₐ⁻¹A)/(aᵀCₐₐ⁻¹a), with variance s² = 1/(aᵀCₐₐ⁻¹a). Write L = CᵦₐCₐₐ⁻¹ and u = b−La. The prediction LA + gu has residual covariance Cᵦᵦ − LCₐᵦ + s²uuᵀ. Its quadratic score equals the difference between the joint and auto-only minimized scores. A separate precision-matrix calculation checks both the mean and covariance. The gain is the only quantity reserved from TE. Background parameters already use Planck.

The OPH-tilt score rises to 41,078 if the predicted TE is set to zero and 118,024 if its sign is reversed, holding the measured covariance fixed. Those deliberate controls test sign sensitivity. The templates themselves differ by just 0.302 in the full covariance norm. The curve cannot establish a native source for either template.

## The joint tilt and vacuum comparison

For a cell area P in Planck units, the conditional generator formula gives 1−nₛ=P/48. Identifying the full screen of N=20×4²⁰² cells with a de Sitter horizon gives Λℓₚ²=12π/(NP). If the two areas agree, **(1−nₛ)Λℓₚ²=π/(4N)**. This identity is [proved in Lean](../../../Lean/Screen/FiniteCmbBandpower.lean). Define V=ΩΛ(H₀/100)², with H₀ in km/s/Mpc. Its factor of 100 sets the units. The joint condition is R=(1−nₛ)V/0.01037870376425=1 at the stated central conversion constants. A common area and a particular value of that area are separate predictions.

The [horizon calculation](../../../model/cosmology.py) uses P=1.6309682414, giving nₛ=0.966021495, Λ=1.07082×10⁻⁵² m⁻² and V=0.3054491. The [archived tilt comparison](../tilt_posterior/README.md) uses the distinct coordinate P_C=1.630968209403959. Substituting it in both formulas changes nₛ by 6.67×10⁻¹⁰ and V by 5.99×10⁻⁹. No reported threshold count changes. Level 202 has astronomical selection ancestry. Density, orientation, horizon and unit calibrations are hypotheses. No sky parameter is tuned here to remove a discrepancy.

| Public flat ΛCDM posterior | nₛ | V | R | (V₍₂₀₂₎ − mean)/SD |
| --- | ---: | ---: | ---: | ---: |
| CMB as used by DESI | 0.96350 ± 0.00395 | 0.30797 ± 0.00724 | 1.081 ± 0.103 | −0.35 |
| Same CMB + DESI DR2 BAO | 0.96930 ± 0.00330 | 0.32406 ± 0.00434 | 0.958 ± 0.098 | −4.28 |
| P-ACT-LB | 0.97426 ± 0.00338 | 0.32430 ± 0.00562 | 0.803 ± 0.099 | −3.35 |

![Posterior covariance ellipses for the tilt and vacuum density, with the distribution of the common-area ratio](figures/common-area.png)

Each entry is the multiplicity-weighted mean and population standard deviation of a derived quantity computed on each joint draw. Ellipses use the 68% and 95% two-dimensional Gaussian radii. The enclosed weights are 67.6–67.9% and 95.1–95.3%. The fixed pair's squared covariance distances are 1.41, 19.41 and 11.84. The ratio can pass when the fixed pair misses. The ACT combination gives a central 95% interval of 0.602–0.991 for R. These conditional summaries are correlated and retrospective. They supply no independent probabilities for OPH or model-selection significance.

- [DESI DR2 release](https://data.desi.lbl.gov/public/papers/y3/bao-cosmo-params/README.md) and [analysis](https://arxiv.org/abs/2503.14738). CMB uses Planck low-multipole TT and EE, CamSpec NPIPE TT, TE and EE, and joint Planck and Atacama Cosmology Telescope (ACT) DR6 lensing. The joint sample adds DR2 baryon acoustic oscillations (BAO). We use all released rows to match the [existing reanalysis](../fixed_capacity_wlaw/official_desi_dr2_chain_audit.py) and repeat after discarding the initial 30% and 50% of each ordered chain. The joint V offsets are −4.27 and −4.28. The [eight input hashes](desi_sha256.json) match the [release checksums](https://data.desi.lbl.gov/public/papers/y3/bao-cosmo-params/dr2_vac_dr2_bao-cosmo-params_v1.0.sha256sum).
- [ACT DR6](https://arxiv.org/abs/2503.14452) and [release instructions](https://portal.nersc.gov/project/act/dr6.02/chains/README_chains.html). P-ACT-LB adds ACT primary spectra with the specified Planck cuts, lensing and **DESI DR1**. It changes several inputs. The CAMB archive uses the recommended 50% cut per ordered chain. The audit checks 60% and 70%, and drops each chain in turn in all groups. The retained ACT weight at or below the tilt is 3,114 of 508,985. Multiplicities in correlated chains are not independent counts.

## Why the distance information matters

[Thirteen DESI DR2 distances and their covariance](https://github.com/CobayaSampler/bao_data/tree/b7b8a36e9bccb063081f811f323cada21ab5fbdd/desi_bao_dr2) give a direct check. Use H₀, Ωₘ, ΩΛ and the drag ruler on each CMB-only draw. Integrate the flat distance law with the residual fraction in radiation and nonrelativistic neutrino matter at low redshift. Multiply its weight by exp(−χ²/2) for the released vector. This gives V=0.32418 ± 0.00459. The separate joint chains give 0.32406 ± 0.00434. On all 59,891 joint rows our maximum absolute error against the supplied BAO χ² is below 0.00047. Leaving out one redshift at a time gives means from 0.32009 to 0.32493. No single redshift explains the shift. Reweighting has finite sampling error. The inverse sum of squared normalized weights is about 2,046 before accounting for serial correlation.

For the separate **fixed-shape** comparison use a dust fraction of 0.3153, no radiation and a 147.05 Mpc ruler. The fixed H₀ values 67.4 and 66.7912 give χ²=29.23 and 66.01, respectively. Fitting only the ruler gives 14.28 in both cases. An overall rate changes every predicted distance by the same factor, leaving the transverse-to-radial ratio unchanged. The OPH rate alone therefore cannot improve this comparison. The [BAO observer analysis](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/model/candidate_laws/reciprocal_seam/openwave/row_28/BAO_OBSERVER_CHECK.md) describes what would have to change in the line and angle readings.

## Reproduction

Python 3.11 or later with NumPy and SciPy suffices for the local tests. Matplotlib draws the figures. No simulated skies, new microscopic preparations, external sampler or download are required. Run at the repository root.

```sh
q=code/cosmology/public_sky
python3 -B "$q/compare.py" --figures
python3 -B "$q/test_comparison.py" -v
```

To verify the projections from the original releases, run `python3 -B "$q/project.py" /path/to/cache --download`. The cache needs about 280 MB and curl. The reader checks every digest and streams the ACT tar members. The three gzip tables retain original tokens in order, prefixed by chain number, then weight, ns, H0 and omegal (ACT uses omega_de). DESI rows additionally retain omegam and rdrag. Joint rows also retain chi2__BAO. The software checks the uncompressed table hashes, allowing different gzip implementations.
