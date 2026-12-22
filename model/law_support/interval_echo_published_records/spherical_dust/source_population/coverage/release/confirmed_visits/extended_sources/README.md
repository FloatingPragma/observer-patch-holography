# Which source histories survive the galaxy and cluster measurements?

Two simulated observers can infer how long a stored emitter survives from two quiet readouts. A separately weighed native contact gives the same lifetime. That lifetime predicts the frequency of a later positive energy receipt. Transferring the source to the measured ordinary mass in galaxies and clusters with one calibration fails in both directions. Some measured orbits require more attraction and some require less. The additional work on the receiving contact is a measured precursor. Connecting it to the proper stress that enters the Einstein equation at the ordinary coupling is a distinct physical premise. [Numbered dark-sector results 4.15–4.17](../../../../../../../../../cosmology/oph_dark_matter_paper.pdf) · [Protocol](PROTOCOL.md) [Paired ordinary passages](ordinary_passage/README.md) measure the two-contact entropy derivative at equal total energy. [Disk-plane forces](disk_gravity/README.md) include the extended atomic disks.

## Reading the lifetime without opening an emitter

Four, three and four material slots are stocked at three source owners with probabilities one half, one quarter and one eighth. The ordinary survey independently measures first visits to six receiver regions. To store a receipt, both observers must each reach the same labelled source twice, and an ordinary contact must pass the report. Each later appointment makes four fresh visits. At the source, a separate contact replaces a slot from its external stock when its passage meter clicks. A blank contact always replaces it. A written contact with a single passes with probability one quarter. A double leaves the slot intact. The clock, external stock and addressed contacts specify the apparatus. [Native generator and fully followed trials](native.py) · [Observer records](records.json)

For one slot let \(a\) be the calibrated probability that its occupied emitter passes all four visits and the contact, \(q\) its fill probability, and \(s\) its probability of retention per appointment. An observer records no receipt with probability \(B=1-qa\). A second quiet record \(j\) appointments later has joint probability \(B^2+s^j q(1-q)a^2\). Independent slots multiply these joint probabilities. The common retention is identifiable as soon as one slot can alternate between occupied and empty and has a nonzero response. The two-time fit uses the frequencies of both equal terminal outcomes, the one-appointment quiet bank and the independent stock and survey readings. Lags two and four are separate checks. [Proof and intervals](replay.py) · [Lean identities](../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ExtendedSources.lean)

| Material source control | Retention inferred from the two reports | Retention measured by the independent native contact |
| --- | ---: | ---: |
| Blank refill contact | 0–0.060 | 0–0.000026 |
| Written single | 0.679–0.830 | 0.7470–0.7534 |
| Written double | 0.929–1 | 0.99997–1 |

These outward intervals use a simultaneous 99% count allowance. Independent contact calibration predicts 0.3907–0.4010 receipts per launch on a second receiver. Using only the quiet-pair lifetime widens the prediction to 0.3841–0.4051. Individual native paths, writing, passage, retention and return events give **6,508 receipts from 16,384 starts** over 44,986 appointments. Of the admitted receipts, 3,192 give the odd-energy outcome at the \(\pi\) clock delay. The two possible written-contact energies are 8 and 9, and the quiet reference has zero energy. These joint counts give \((8\times6508+3192)/16384=3.37256\) exchange units per original launch, with a simultaneous counting interval of 3.198–3.550. Summing over all six regions, one-appointment quiet rates alone put a lower bound of 10.23 units on fresh-cohort storage. Independent return and phase banks give 11.84–12.45. All readings are from the simulation. [Raw records](records.json) · [Independent reductions](analysis.json)

## What the source law predicts in space

For a population with independent Poisson intensity \(dm/m_0\), a tagged emitter is read with probability \(a=\tfrac14\min(1,(0.8\,{\rm kpc}/d)^4)\) per appointment. Put \(u=1-s(1-a)\). The exponent of the no-receipt probability at return \(t\) receives
\[
D_t(a,s)=\frac{a(1-s)t}{u}+\frac{s a^2}{u^2}[1-(1-u)^t]
\]
per unit intensity. The stored fraction is the return-clock average of \(1-\exp[-\int D_t\,dm/m_0]\). At fresh and permanent inventories \(D_t=ta\) and \(D_t=1-(1-a)^t\), respectively. Every independent replacement history lies between those endpoints, even if the lifetime differs across emitting locations. Averaging the measured received energy into a spherical gravitating density, using a three-dimensional diffusion probability in kpc, supplying the work, and using a single ordinary optical and dynamical coupling are astronomical assumptions. NGC 3198 alone fixes the mass per emitter and full stored density. [Source integration](spatial_transfer.py) · [Enrolled forecasts](forecasts.json)

| Source law and conversion | Held SPARC speeds within two quoted errors, out of 332 |
| --- | ---: |
| Ordinary disk forces alone | 26 |
| Independent new emitters each appointment | 70 |
| Measured single-contact lifetime, same conversion | 72 |
| Same emitters at every appointment, same conversion | 74 |
| Measured lifetime, both conversions refitted on NGC 3198 | 66 |
| Same emitters, both conversions refitted on NGC 3198 | 64 |

The independent exact bounds exclude **155 speeds below** and **72 above** the quoted intervals for every lifetime in the tested family at the original conversion. Among 184 held rings at least 1.6 kpc from the centre and inside the measured ordinary map, 75 are below and 66 above. Even allowing a common gain to multiply the extra mass makes **at most 143 of 332** intervals compatible. At 4.47 kpc in NGC 2841 the gain must exceed 6.53. At 6.46 kpc in NGC 5055 it must be below 0.246. This tests the shape of the predicted source as well as its strength. The galaxies and failed compact-source measurements were known. The intervals use the released fixed ordinary templates and quoted speed errors. Distance, inclination and stellar mass systematics are shared within each galaxy. [Positive rational orbital enclosures](disk_bounds.py) · [SPARC velocities](https://doi.org/10.3847/0004-6256/152/6/157) · [Leroy ordinary maps](https://doi.org/10.1088/0004-6256/136/6/2782)

### What changing the shape of the source can change

Dark-sector Corollary 4.17 keeps the emitter mass at each radius and allows any angular distribution, including a disk. The fresh response is an upper bound for each independent renewal lifetime. Rotating a source and a receiver together preserves the visit kernel. Averaging over rotations therefore averages the receiver exposure. Its concave storage probability makes the total stored mass inside a sphere greatest for the uniform angular distribution. The 155 deficient spherical enclosed masses survive this freedom. The 72 excesses use the spherical source calculation. Direct integration of the signed force in the disk plane gives 79 of 332 held speeds within two quoted errors for the extended maps and one calibrating galaxy. [Equatorial forces](disk_gravity/README.md)

In the executable two-receiver comparison the site-to-receiver probabilities per emitter are one quarter nearby and one sixteenth across the shell. A Poisson mean of 32 log(2) emitters is either concentrated at one site or divided equally. The quiet probabilities are powers of one half. Enumerating all 256 equally likely eight-bit comparison records per receiver gives 255 and 192 receipts for the concentrated placement against 248 and 248 for the uniform placement. One directional count increases while the aperture total falls by 49. This count is an exact check of the specified sky transfer. [Aperture and directional counts](disk_bounds.py) · [Finite symmetry proof](../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ExtendedSources.lean)

## What the independently measured cluster gas permits

X-COP provides 12 X-ray density profiles and Herbonnet et al. report 100 optical lensing apertures. The five common identifiers are enrolled. The X-ray inputs are the original nonparametric electron-density profiles and physical shell boundaries. The optical apertures use background shear, an NFW deprojection and the authors' simulation correction. X-ray hydrostatic masses do not enter the calculation. The two centres differ by 2.9–29.2 kpc. [FITS inputs and provenance](inputs.json) · [X-COP release](https://dominiqueeckert.wixsite.com/xcop/data) · [Herbonnet et al.](https://doi.org/10.1093/mnras/staa2303)

The following are **lower calculated masses divided by upper optical masses**, rounded down. Mass includes ordinary hot gas and its induced storage. For each X-ray shell, subtract two quoted error intervals and a further 20% calibration allowance. Lower the optical radius by two intervals, grant the measured centre difference plus another 50 kpc, and increase the optical mass by two intervals and a further 10%. Subtract a background of \(1000\,M_\odot/{\rm kpc}^3\) over the largest allowed lensing aperture. These joint allowances are a sensitivity test with correlated observational inputs. A ratio above one excludes that transfer under the stated assumptions. A smaller lower bound leaves the test inconclusive.

| Cluster | Fresh, smooth | Measured lifetime, smooth | Measured lifetime, \(C\le1.69\) | Permanent, smooth |
| --- | ---: | ---: | ---: | ---: |
| A85 | 1.34 | 1.15 | 0.83 | 0.64 |
| A1795 | 1.24 | 1.05 | 0.77 | 0.53 |
| A2029 | 1.77 | 1.52 | 1.10 | 0.85 |
| A2142 | 2.06 | 1.76 | 1.28 | 0.95 |
| ZwCl 1215 | 1.54 | 1.30 | 0.95 | 0.68 |

Here \(C=\langle\rho^2\rangle/\langle\rho\rangle^2\) in a source shell. The X-COP reconstruction uses the azimuthal median to suppress bright clumps. Interpreting its lowered density as a lower bound on the three-dimensional RMS, with \(1.14m_p\) per electron and the indicated clumping cap, is a physical input. Under that assumption the moment inequality covers arbitrary angular structure, including structure below the radial bin size. The separate mean-to-median measurement for A2142 gives \(\sqrt C\simeq1.1\) inside \(R_{500}\), and \(1.18\pm0.06\) at \(R_{200}\). Projection and unresolved scales limit what those data establish about individual shells. [Tchernin et al.](https://doi.org/10.1051/0004-6361/201628183)

The proof first normalizes a positive kernel confined within the measuring aperture. Concavity of \(1-e^{-x}\) bounds the received mass below by the source response integrated over each protected shell. Weighting points by their emission density makes the ratio of second to first moment the mean density relevant to this bound. Integer lower estimates round shell volumes, gas conversion, visit kernels, probabilities and the truncated return clock outwards. A separate quadrature uses the actual 3D shell overlap and both limiting source histories. [Integer mass enclosures](proof_bounds.py) · [Continuous sensitivities](apertures.py) · [Central forecasts and refined integrations](forecasts.json)

## Outer disks and hot galaxy gas

NGC 2841 has an independent outer neutral-gas map. Through the common 20–49.19 kpc aperture, adding the measured H I plus helium to the original stellar and gas map places zero of 15 speeds inside two quoted errors with the measured lifetime. Extending the reported 3:1 stellar-to-gas surface-density ratio on the radio geometry places three inside. That transplantation implies \(1.14\times10^{10}\,M_\odot\) of stars between 30.70 and 49.19 kpc, whereas the optical study reports \((1.4\pm0.2)\times10^8\,M_\odot\) beyond 30 kpc. The warp, differing sky apertures and optical conversion affect their registration. The separate capped test grants any placement of \(1.8\times10^8\,M_\odot\) of outer stars and the full positive-source bound. The 17–20 kpc gap and gas outside the measured radio aperture supply zero additional emitters in this comparison. The published ordinary disk force is retained on every ring. [THINGS gas map](https://www2.mpia-hd.mpg.de/THINGS/Data_files/NGC_2841_NA_MOM0_THINGS.FITS) · [Jielai Zhang et al., Dragonfly stellar disk](https://arxiv.org/abs/1802.02583)

For the eROSITA MW-, M31- and twice-M31-mass samples, the nominal hot-gas profiles and a central stellar component give approximately 264, 259 and 327 km/s at 291.07 kpc with the measured lifetime. Varying the reported total baryon fractions by one quoted error gives 136–344, 190–312 and 290–360 km/s at fixed profile shape. At the nominal stellar masses, the optical lens survey's morphology-dependent mass proxies place the first sample in bin 3 (218.50 km/s) and the second in bin 4 (267.81 km/s). For the third sample only the late-type proxy is inside the enrolled bins. These are different selected populations. The X-ray virial masses, temperatures and deprojection are inputs, and the nonlinear response of a mean profile is distinct from the mean response of individual galaxies. This comparison illustrates sensitivity to measured extended gas. The five cluster comparisons use matched objects. [Yi Zhang et al., eROSITA profiles](https://doi.org/10.1051/0004-6361/202449412) · [Mistele et al., lens bins and mass conventions](https://arxiv.org/html/2406.09685v1)

## Reproduction

From the research root use the locked scientific Python environment. The native generator and the transfer generator compare their results with the enrolled data. The independent reader uses standard-library Python, the original aperture FITS rows, finite clock arithmetic and the enrolled galaxy maps. The optional acquisition verifies the original source archives and their public checksums.

~~~sh
export PYTHONPATH=code:. OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
PKG=model.candidate_laws.interval_echo_published_records.spherical_dust.source_population.coverage.release.confirmed_visits.extended_sources
.venv/bin/python -B -m "$PKG.native"
.venv/bin/python -B -m "$PKG.transfer"
python3 -B -m "$PKG.replay"
.venv/bin/python -B -m "$PKG.acquire" --cache /tmp/oph-diffuse-source
~~~

