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

Run from the RER root after the thermal and inertia receipts are available.

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.observer_mass_units --verify
```
