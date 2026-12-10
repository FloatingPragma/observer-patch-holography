# What would a receiving observer weigh?

Level 13 has two independent source–receiver preparations of a charged weak stock. A receiving observer measures one quantity from the tagged excess phase or from thermal odds against an agreed blank. On a released guide, an independently booked momentum survey gives another quantity, the inertial mass from the curvature of the tag's energy. [Named observer records and unit conversions](observer-mass-units.json) · [Executable](observer_mass_units.py)

| Receiving observer and support | Energy gap from entropy, exchange units | Independent phase gap | Inertial mass, guide units, 99% interval |
|---|---:|---:|---:|
| 1,014,049, compact chamber | 43.034 | 42.960 | — |
| Same tag, 18-port guide | 15.900 | 16.020 | 0.994 [0.937, 1.058] |
| 1,014,051, compact chamber | 42.870 | 42.951 | — |
| Same tag, 30-port guide | 15.713 | 15.986 | 0.991 [0.895, 1.110] |

The compact readings use measured counts for the local tag and corroborated whole-chamber vacancies with the prescribed bath temperature. The guide readings use the separately fitted thermometer on a detector spanning the guide. A guide inertia unit represents $\hbar\tau/a^2$, where $a$ is a surveyed guide-port spacing and $\tau$ is the duration of one unit of exchange exposure. The inertia estimates use withheld small positive and negative momenta. An additive stock energy shifts the 16-unit minimum while leaving the measured curvature unchanged. [Regional thermal odds](COMPACT_THERMAL_WEIGHT.md) · [Energy and momentum readouts](GUIDE_INERTIAL_MASS.md)

The guide entropy measurement independently recovered inertias **1.00085** on the 18-port guide and **0.99903** on the 30-port guide. It obtains kinetic energies from the relative frequencies of quiet seam comparisons at opposite momenta. A common stock energy offset cancels, providing a way to weigh inertia by entropy without fitting the 16-unit zero-current gap. [Observer entropy and guided inertia](GUIDE_ENTROPY_INERTIA.md)

## The unit the observer can use immediately

On matched copies we booked a replica of the two-mode local reference hand on the same exposure controller used by the collider. Its port-zero sine and cosine acquisitions supplied the angular reference frequency. The observed stock-to-hand frequency ratios were **31.00 and 31.20** in the compact chambers, then **11.56 and 11.61** on the guides. This assigns a local frequency unit from material readings. The common controller is supplied in this experiment. A physical second per exposure still needs an independent clock comparison. [Hand definition and original frequency measurements](../../CLOCKS.md) · [New count panels](observer-mass-units.json)

## Converting a balance reading

If one exchange exposure lasts $\tau$ seconds, a gap $g$ in radians per exposure has physical energy $\hbar g/\tau$. Its mass equivalent is $m_E=\hbar g/(\tau c^2)$. The guide's inertial mass instead uses $m_I=m_{\rm guide}\hbar\tau/a^2$. Establishing that the two instruments weigh the same relativistic rest mass requires a common physical reference, a clock and a ruler, with a matched low-momentum mass shell on the identified excitation. The two guide meters would coincide at $c\tau/a\simeq4$. The measured charged-band maximum is near one port per exposure. Its speed supplies no independent physical light calibration. [Measured inertia and conditional speed](GUIDE_INERTIAL_MASS.md) · [SI defining constants](https://www.bipm.org/en/measurement-units/si-defining-constants)

| Explicit convention | Compact balance, receivers 1 and 2 | Guide balance, tags 1 and 2 |
|---|---:|---:|
| Set the 43-unit reference to the tabulated electron energy | 0.51140 and 0.50946 MeV/$c^2$ | 0.18895 and 0.18673 MeV/$c^2$ |
| Set the duration of a booked $\pi/6$ pulse to one Planck time, and transfer its rate to the collider | 0.4904 and 0.4885 mg of mass equivalent | 0.1812 and 0.1791 mg of mass equivalent |

The electron anchor sets each exchange energy unit to 11.8837 keV, or $2.11846\times10^{-32}$ kg of mass equivalent. It makes an electron-scale compact reading by construction. The Planck-time convention sets $\tau=6t_P/\pi=1.02965\times10^{-43}$ s, so each exchange energy unit has mass equivalent $1.13958\times10^{-8}$ kg. At this Planck-pulse scale the 43-unit gap exceeds the physical electron's energy by about $5.38\times10^{23}$. Taking this specific compact gap to be an electron and giving the collider that pulse duration are mutually incompatible with the tabulated electron mass. The clock documentation identifies the conversion as a hypothesis about the booked pulse. Assigning one Planck time to a full unit of exchange or to a journal update would be a different convention. [PDG electron benchmark](https://pdg.lbl.gov/2026/tables/rpp2026-sum-leptons.pdf) · [Local clock calibration](../../clocks/UNITS.md) · [CODATA Planck units](https://physics.nist.gov/cuu/Constants/Table/allascii.txt)

For an illustrative inertial balance in kilograms under the Planck-pulse convention, additionally assign each guide port spacing one Planck length, $a=ct_P$. The two guided stocks then weigh **41.31 and 41.19 micrograms** by momentum response, compared with about **181 and 179 micrograms** by gap energy divided by $c^2$. The native ruler and clock records presently leave these assumptions free. The quoted conditional conversions do not identify the particle or provide an independently measured SI scale. Neither instrument measures the support force in a gravitational field.

## Conditional energy intervals for particle candidates

The benchmark assigns the 43-unit compact weak excitation an energy of 510,998.95069 eV. This sets one unit to 11,883.69653 eV. Applying the same factor to a second apparatus assumes that one unit of exchange exposure has the same physical duration in both. Each detector keeps its own reference preparation. Each sampling interval below is rounded outwards and carries the uncertainty of its own source. The table treats the benchmark's central value as the chosen scale. [Electron benchmark](https://physics.nist.gov/cgi-bin/cuu/Value?mec2mev) · [Source intervals and conversions in eV](observer-mass-units.json)

| Candidate targets | Observable and reference | Native exchange units | Conditional energy |
|---|---|---:|---:|
| Electron, muon, tau | First bound transition of the same negative stock on the electrically confining ring, by clock | 0.66263–0.71899 | 7.874–8.545 keV |
| Same negative stock | Same transition, from local electric and exchange work | 0.64245–0.73562 | 7.634–8.742 keV |
| Electron, muon or tau neutrino | Held stationary transition of a neutral stock between two internal guide modes | 0.000159884–0.000160424 | 1.9000–1.9065 eV |
| Up, charm, top | Whole weak-singlet preparation with its common colour spectator, against the vacant ring | 18.9515–18.9884 | 225.21–225.66 keV |
| Down, strange, bottom | Corresponding weak-singlet preparation with the same spectator | 18.0252–18.0621 | 214.20–214.65 keV |
| Three-colour group tested for baryon binding | Selected stationary excitation above the filled, polarized ring | 0.655596–0.677597 | 7.790–8.053 keV |

The clock and work rows resolve the same bound charged gap. The neutral gap is the energy an observer supplies to switch modes at zero longitudinal momentum. Using only its two moving readings gave the independent forecast **1.8990–1.9085 eV** on this scale. Adding a common energy per stock leaves all three transition readings unchanged. Free rest energy requires a comparison sensitive to this offset, such as the calibrated momentum difference on the same tag in two moving frames. [Charged clock and work](stationary_recoil_lines/README.md) · [Neutral moving forecast and held transition](../row_30/inferred_rest_gap/README.md) · [Mechanical energy comparison](opposite_boosts/README.md)

The quark-like entries weigh the candidate, spectator and their interaction together. The recorded energies distinguish the two singlet preparations. The two weak-doublet preparations share the same exact spectrum. Within each charge family the detector gives the same reading for all three proposed flavour labels. Subtracting the isolated spectator would also retain the interaction energy. The three-colour group is a different experiment. Each constituent is a colour change on an occupied site and carries zero excess electric charge relative to that site. The pre-filter binding preparation gave a mean energy of 8.501–8.764 keV against a breakup threshold of about 11.884 keV on the same scale. [Spectator energies and controls](../../particles/standard_model/QUARK_SPECTROSCOPY.md) · [Three-colour energy and identity](../row_13/colour_trimer/README.md)

One structural bound covers every one-stock orbital of the intact exchange chamber with an otherwise vacant background. Its 40–54 exchange units convert to **0.475–0.642 MeV**. If the compact 43-unit line sets the electron scale, choosing three orbitals of that chamber cannot reproduce the observed electron, muon and tau mass hierarchy. The bound applies to those orbitals. Their free propagation, identities and physical mass scale require separate evidence. [One-stock enclosure](../../particles/WEIGHING.md)

| Other targets | Reading supported by the candidate experiments |
|---|---|
| Photon | The calorimeter bounded the energy in the emitted field at two waits, 0.24305–0.24932 and 0.10297–0.10924 in field-work units. A physical conversion needs the field energy scale or a verified transfer to the material clock. The amounts depend on the launch and wait. [Field calorimetry](closed_field_work/README.md) |
| Gluons | Eight colour response directions are resolved across prepared backgrounds. These readings supply neither a rest-energy interval nor a physical upper limit on a gluon mass. [Colour and vector detectors](../../particles/standard_model/BOSONS.md) |
| W⁺, W⁻ and Z | A separate weak-response calibration assigns the W channel 80.3625 GeV. Under the proposed stiffness-to-mass relation the held Z readings give 159.560–161.217 GeV for equal port-word norms and 105.583–106.911 GeV for half central gain. The two preparations test the relation. A physical propagating W or Z pole requires its own energy and momentum record. [Weak-response calibration and controls](../../particles/standard_model/BOSONS.md) |
| Higgs | A marked-link exchange drive gave a signal at the preselected angular frequency 0.61803 per exchange exposure. The electron scale would place that frequency near 7.34 keV. The uniform radial control gave no resolved line at the remote receiver. These comparisons leave the Higgs rest energy undetermined. [Scalar and electric pulse controls](../../particles/standard_model/BOSONS.md) |
| Conjugate charged candidates | On the same vacant guide, the loaded positive four-stock preparation reads 225.66–225.94 keV and the negative single reads 201.89–202.16 keV under the 43-unit scale. These are whole prepared energies against the vacant guide. Extending a mass interval to an antiparticle requires the corresponding identification and energy comparison. [Matched conjugate spectra](../../particles/standard_model/CONJUGATE_RELEASE.md) |

An independent comparison with a physical clock of known frequency would test the scale itself. For a spectral gap of g radians per unit of exchange exposure lasting τ seconds, the physical energy is **(6.5821195695 × 10⁻¹⁶ eV·s) g/τ**. For a reference transition of known frequency ν in cycles per second and observed gap gᵣ on the same detector, an equivalent calibration gives E = hν(g/gᵣ). If duration is bounded between τ₋ and τ₊, a positive gap in [g₋, g₊] gives an interval from ℏg₋/τ₊ to ℏg₊/τ₋. The 43-unit convention corresponds to τ ≈ 5.539 × 10⁻²⁰ s. Identifying a free particle also requires an agreed reference for that particle's total energy. [Clock transfer and scale controls](../../clocks/UNITS.md) · [SI defining constants](https://www.bipm.org/en/measurement-units/si-defining-constants)

Run from the RER root after the thermal and inertia receipts are available.

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.observer_mass_units --verify
```
