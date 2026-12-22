# Does a physical horizon clock predict the astronomical vacuum scale?

**The measured acoustic distances confirm the level-202 discrepancy on the flat constant-vacuum branch.** Starting from all 13 DESI DR2 distance readings and their covariance, the reconstructed acoustic χ² differs from the original by at most **0.000462** across all 59,891 released joint samples. The conditional screen prediction is **2.7972892 × 10⁻¹²²** in Planck units. The released DESI+CMB mean is **(2.96770 ± 0.03978) × 10⁻¹²²**, a difference of **−4.2843 posterior standard deviations**. This is a comparison with a cosmological posterior under stated assumptions. The finite construction gives a nearby discrete integer. Selecting a horizon and a physical entropy price from observer records remains necessary to predict an absolute scale. [Original distance release](https://data.desi.lbl.gov/doc/papers/dr2/) · [All weighted numerical results and chain splits](sky.json) · [Screen equation](../README.md)

![Vacuum amplitudes and credible intervals from the original and reweighted survey chains](survey-comparison.svg)

## Where the astronomical discrepancy enters

The following comparisons use the same 78,090 microwave-only Planck+ACT draws. Each quoted number is the predicted amplitude minus the relevant posterior mean, divided by that posterior’s standard deviation. The common-CMB reweighting has an effective sample size of 2,046 by row weights. Its four separate chains give offsets from −4.51 to −3.78. The original direct joint chains have a row-weight effective size of 36,194 and offsets from −4.34 to −4.19. Effective size here counts weight concentration and does not correct for chain autocorrelation. The reported −4.2843 comes from the original direct joint chains. [Original chains and extraction hashes](cmb-inputs.json) · [Survey inputs](survey-inputs.json)

| Data added to the common CMB sample | Screen offset in posterior SD |
| --- | ---: |
| No acoustic measurement | −0.348 |
| Eight Sloan galaxy and quasar distance coordinates | −1.069 |
| Dark Energy Survey full angular profile | −0.790 |
| Dark Energy Survey with DESI footprint removed | −0.510 |
| All seven DESI tracer groups | −4.085 |
| DESI plus the footprint-excluded DES profile | −4.143 |
| DESI replacing its Lyα pair with the published 2026 full-shape pair | −3.982 |
| Revised Lyα DESI combination plus the footprint-excluded DES profile | −4.048 |
| DESI with every quoted standard error doubled as a sensitivity test | −1.747 |

Deleting one DESI tracer group at a time leaves the level **3.14–4.11 posterior SD** below the corresponding posterior mean. The closest is obtained after removing the second luminous-red-galaxy bin. The individual tracer covariances reassemble to the combined table’s published precision. The largest underlying difference is \(2.17\times10^{-10}\) or less in one covariance entry. Interchanging radial and transverse Lyα labels instead gives a discrepancy above 94,000 in χ² on every joint draw. A separately implemented distance integral checks the complete DESI quadratic form on every joint row. [Original likelihood implementation and controlled reductions](sky.py) · [Independent standard-library replay](check.py)

At the fixed screen rate and conditional on the six other tracer populations, the strongest of the thirteen individual coordinate disagreements is the transverse distance at \(z=0.934\). Its two-sided predictive tail is 0.00439. Searching all thirteen coordinates gives a minimum adjusted value of 0.0570 at the registered 0.05 km/s/Mpc kernel width. A common shift of **−1.245%** in predicted distances gives the best conditional fit, with a 68% profile interval from −1.524% to −0.966%. Applying that shift as an OPH prediction would require an independently calibrated physical mechanism. The older galaxy measurements, the footprint-masked photometry and the updated 2026 Lyα distance identify no specific DESI error that accounts for the offset. A new reduction of unreleased spectra or a different expansion model would test a further question. [Forecast and scale derivation](PROOF.md) · [Updated Lyα joint measurement](https://arxiv.org/html/2607.27410v3#S5.E26) · [Independent footprint selection](https://arxiv.org/abs/2601.14864)

## What the original Sloan collaboration inferred

These four results preserve the collaboration’s original 2020 likelihoods, priors and weights, including its Planck Plik calibration on the microwave branches. The full BAO combination includes galaxy populations and Lyα information beyond the eight Gaussian distance coordinates used in the common-CMB comparison. The abundance-calibrated fit does not use a microwave-background likelihood. They share sky tracers and are reported as distinct analyses. Means and standard deviations are in units of 10⁻¹²² for Λ times squared Planck length. [Original Sloan release](https://www.sdss4.org/science/final-bao-and-rsd-measurements/) · [Version resources and repository checksums](sloan-repository.json) · [Original priors, likelihoods and tabulation fingerprints](survey-inputs.json)

| Official fit | Rows across all four chains | Mean ± posterior SD | Screen offset in posterior SD |
| --- | ---: | ---: | ---: |
| Sloan analysis · Planck CMB only | 42,181 | 2.83452 ± 0.08608 | −0.433 |
| Sloan analysis · CMB and all published BAO | 40,120 | 2.88043 ± 0.06217 | −1.337 |
| Sloan analysis · CMB and BAO excluding Lyα | 78,093 | 2.87251 ± 0.06150 | −1.223 |
| Sloan analysis · BAO and the abundance calibration | 17,365 | 2.91307 ± 0.08635 | −1.341 |

## What a distributed observer clock actually records

At every enrolled gateway observers retain self and cross comparisons of two independent isotropic stocks. Each fresh native spin advances on a booked service and is then measured against its initial orientation. The duration ends at the first departure. The complete record includes the signs accumulated until that same departure or the 256th comparison. Two different material triplets and two independent trial banks test both readouts. The equal or opposite source-sector relationship is inferred from what the two observers share. [Registered choices and falsifiers](DESIGN.md) · [Native acquisition](acquire_clock.py)

| Archived screen and choice of material hand | Gateways with zero turn | Duration information, nats/triangle | Complete record, nats/triangle |
| --- | ---: | ---: | ---: |
| Level 0, first triplet | 8 / 30 | 0.022631 | 0.509066 |
| Level 0, second triplet | 8 / 30 | 0.021790 | 0.659893 |
| Level 6, first triplet | 96,332 / 122,880 | 0.006636 | 0.877681 |
| Level 6, second triplet | 96,332 / 122,880 | 0.006494 | 0.911498 |

A silent gateway still produces the records that distinguish the two preparations. For it, any faithful material hand confined to one sector stays put because both native rotation generators vanish identically. Thus the proposed whole-screen completion event cannot occur. In the independent-thinning class the full waiting time alone carries at most 0.049020 nats/triangle even with unlimited visits. At the fixed registered deadline, the level-6 silent gates alone guarantee at least **0.80450 nats/triangle** if complete signs are kept, independently of what hand is installed elsewhere. Across all six archived spheres the guaranteed contribution rises from 0.27366 at level 0 to 0.81416 at level 13. The central 95% interval inferred from the baseline sky fit would require **0.37454–0.39467** under this area identification. These are results for the observed gate populations and stated independent-stock preparation. Assigning their information to a level-202 horizon requires a physical population and area measure. [All archived levels and exact lower bounds](quiet-gates.json) · [Proof and controls](PROOF.md) · [Statistical uncertainties](clock.json) · [Lean statements](SurveyClocks.lean)

The next test directly constructs local angular gateways **at level 202**. The first registered random address contains a silent pair of antipodal ports. Across 32 independent uniform addresses, every assignment was resolved and 21 are silent. This gives a one-sided 99% lower complete-word price of **0.447529 nats per triangle** for this preparation and 256 comparisons. The existence of a silent gateway is established by exact interval arithmetic and is independent of the statistical bound. The finite geometric construction evaluates spherical angles at high precision. No level-202 cosmic evolution was used. [Certified level-202 addresses, archived calibration and derivation](../level202_gateway/README.md)

The paper’s horizon equation also translates this result back into astronomical units. At level 202, if the complete 256-sign information is the physical horizon entropy, its measured lower price gives **ΛℓP² ≤ 2.54860 × 10⁻¹²²** at the stated one-sided sampling confidence. If a positive first-departure *duration* price is used instead, its universal upper bound gives **ΛℓP² ≥ 23.2677 × 10⁻¹²²**. The released joint 95% interval is **[2.88997, 3.04530] × 10⁻¹²²**. Both proposed instrument-to-area identifications miss in a predictable direction. The fixed paper convention gives its separate value of 2.7972892. [Screen equation and data](../posterior.json) · [Executable conversion](check.py)

## Reproduce

From the extracted row run `python3 -I -B current.py`. From this study directory `python3 -I -B check.py` uses only the bundled records and standard Python to reproduce the main results. The deliberate `--swap-forest` control must be rejected. The complete reductions, kernel sensitivities, original data extractions, native sphere records and figure can be regenerated in the RER Python environment. Use the lockfile and Lean toolchain of the source checkout. [Formation and scientific environment](../../REPLAY.md)

~~~sh
python -B acquire_clock.py
python -B quiet_gates.py
python -B acquire_likelihoods.py
python -B sloan_repository.py
python -B acquire_surveys.py
python -B acquire_forest.py
OPENBLAS_NUM_THREADS=1 python -W error -B sky.py
python -B plot_surveys.py
python3 -I -B check.py
~~~

The two acquisition scripts that use the original formation read `MV_ARCHIVE`. Survey scripts accept local original-file caches. Fresh Sloan downloads include four full chains in each of four publicly released analyses. Each of the sixteen Sloan originals is also matched to the repository’s independently returned version resource, byte length and content digest. The bounded replay checks the retained projections offline. [Survey repository metadata](sloan-repository.json) [Horizon comparison and the scope of the theorem](PROOF.md) · [Verification receipt](verification.json)
