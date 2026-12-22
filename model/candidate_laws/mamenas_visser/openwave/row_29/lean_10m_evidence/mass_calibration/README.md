# What the 10M clock fixes about photon and neutrino mass

## Shared positive frequency on two 10M receivers

The two simulated stations independently read the local clear-triplet reference at each of the nine extended receiver arms. Each reference uses two measured archive settings at the same arrival port. A single positive local transition spacing $g$ gives two positive excitation frequencies above the lowest reference rung, $g$ and $2g$. We compared every pairing of these two frequencies across the six independent receiver pairs from the same donor. Station A assigns which of the two lines is higher. Station B then tests that order without a fitted conversion or an excluded pair. This is a held-bank reduction of previously deposited independent Ramsey samples. The source and settings come from the archived contact evidence. The Ramsey samples come from the instrumented replay. [Source phase banks](../../../row_11/large_slice/lepton_search/four_collectors/records.json) · [Held comparisons](results.json)

| Donor core row | Positive-line pairings | Held exclusions | Smallest separation in radians per composed exposure, 99% lower bound |
| ---: | ---: | ---: | ---: |
| 3,714,977 | 4 | 4 | 0.127121 |
| 6,298,743 | 12 | 12 | 0.150371 |
| 9,890,530 | 4 | 4 | 0.341043 |
| 9,899,527 | 4 | 4 | 0.316459 |

All 24 positive-line pairings have disjoint held intervals at the same declared exposure. The bound inherits simultaneous 99% coverage from the phase-analyzer banks. Even the closest pairing would require the longer physical duration to be at least **1.14437 times** the shorter duration to interpret the two local angles as one frequency. No such inter-receiver proper-time comparison is present on these phase banks. The test rules out treating these local phase frequencies as an immediately shared positive line at equal time per exposure. [All phase differences, duration ratios and input hash](results.json)

## Photon

A finite temporal phase can give a frequency once observers calibrate their time and track the same mode. Even with an SI clock and a proven relativistic shell, a given positive energy $E$ can be read on a massless mode with $pc=E$ or a massive rest mode with $mc^2=E$. Those two cases differ by a momentum reading. Extrapolating spatial phase counts to a vacuum frequency additionally requires dispersion and a map from the recorded wave number to physical momentum. The 10M orbital return gave a spatial interference contrast on a prepared clear orbital. Its local calibration banks supply neither that momentum map nor a same-arrival temporal frequency on the orbital. [Observer readout and its scope](../README.md) · [Four exact returned orbitals](../../../row_11/large_slice/lepton_search/four_collectors/README.md)

The separate 409-owner experiment joins the source's coherent release to a cold remote collector with independent clocks. Its two transported orbital lines have calibrated gaps in 0.87640–0.88423 and 1.75688–1.76498 radians per booking. The disjoint intervals reject equal frequency for this emitted pair on the smaller cut. [Joined emission, absorption and clock lines](../../emission_reception/README.md)

The exact Lean light-signal implication is `OPH.LightSignalAdequacySurface.LightSignalPremiseData.physicalFrequency_zero_mode`. For the same mode whose frequency squared equals the calibrated carrier symbol it forces zero frequency at zero momentum. `OPH.LightSignalMaxwellComposition.lightSignalMaxwellReceipt` adds the rank-two transverse and Maxwell-shaped evolution conclusions under the source-counting and lift premises. A separate Lean route, `OPH.ElectroweakBreakingComposition.photon_massless`, proves the vanishing gauge mass form of the unbroken neutral direction. That route requires identifying the archived excitation with the unbroken gauge direction of the declared construction. Each route gives an exact zero once its mode attachment is established. The local nonzero reference gaps in the table concern a different observable. [Zero mode and chart premises](../../../../../../../Lean/Screen/LightSignalAdequacySurface.lean) · [Modal composition](../../../../../../../Lean/Screen/LightSignalMaxwellComposition.lean) · [Unbroken gauge direction](../../../../../../../Lean/Screen/ElectroweakBreakingComposition.lean)

## Neutrinos

Could all three principal phases of one receiver's local reference supply
the three normal-ordered neutrino propagation phases? Reconstruct the
two timed turns at each of the nine clear-triplet receivers. Their product
has ordered eigenphases $(-g,0,g)$. Each independent Ramsey bank resolves
a positive $g$ on the principal branch. Under a common flight energy and
baseline, with these principal phases taken as the unwrapped vacuum
oscillation phases, the ratio of squared-mass splittings would be
$\Delta m^2_{31}/\Delta m^2_{21}=2g/g=2$. The NuFIT 6.1 normal-ordering
fit with IC24 and Super-Kamiokande atmospheric data gives 33.316.
Dividing the extremes of its published marginal three-standard-deviation
ranges gives an envelope of 31.318–35.600. A change of clock units and a
common phase offset both preserve the measured spacing ratio. This
excludes the specified single-reference assignment on all nine receivers.
Additional windings, distinct propagation modes or different exposures
require independent observer measurements. [Measured clock words and ratio check](check.py)
· [NuFIT 6.1 parameter table](https://www.nu-fit.org/sites/default/files/v61.tbl-parameters.pdf)

`OPH.MamenasVisser.Endpoint.oscillation_offset` proves that adding the same constant to the squared masses preserves every difference-only phase input. This ambiguity survives perfect clock calibration. `Endpoint.common_offset` proves that the same shift survives in the charged-side effective squared mass when the measured weights sum to one. The finite endpoint apparatus tests that absolute-offset read on supplied guides with a separately calibrated charged vertex and recoil reservoir. Its endpoint records cannot calibrate the 10M receiver without a source and detector attachment. [Exact shift and pooling identities](../../../observer_metrology/neutrino/Endpoint.lean) · [Endpoint controls and held predictions](../../../observer_metrology/neutrino/README.md)

The separate prepared-flight experiment also distinguishes absolute offsets from motion. It calibrates signed windings and a null displacement and holds out one winding pair after fitting the other two. Both prepared spectra miss the held atmospheric splitting after the solar splitting sets their common scale. This excludes those spectra under that calibration. The 10M archive supplies no flavour-tagged joint emission and reception on a known flight/momentum aperture, so the held local line differences establish no neutrino splitting there. [Flight calibration, held split and controls](../../../../../../experiments/mamenas_visser_family_measurements/neutrinos/mass/README.md)

## Replay

From the RER root:

```sh
.venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.row_29.lean_10m_evidence.mass_calibration.check
```

The replay checks the deposited phase receipt and all 24 comparisons without a new simulation or S3 query.
