# Charge drops and neutral products on a settled level-202 Interval Echo chamber

In the chamber reached by observer zero, a native single-vacancy line cannot supply the energy needed to form even one of the searched neutral vacancy–excess pairs. Its largest possible charged drop is at least **34 exchange units** below that cost in all three preparations. The search covers all **180 vacancy addresses and 32,220 ordered neutral-pair addresses** on the complete material component. It also enumerates **9,900 compact charged parents already carrying a pair** per preparation. No target lepton mass, mass ratio or line assignment enters the search. [Executable search](measure.py) · [Results and simulated detector records](results.json)

## Source and observer instruments

The source is the strict Interval Echo realization at level 202 and seed 20261126. The wide replay at 110 and 155 decimal digits gives the same reciprocal contact records at every reached port and every incident written boundary. The 180-port component spans 15 owners, with 409 live links, 55 written links inside the component and 17 written exterior links. Its last incident write is at tick 27. The terminal address list and all 32,400 round-trip entries agree with the deposited level-202 clock comparator. The cut consists of actual written seams and encloses the whole live material component. [Independent chamber and clock receipts](../../../../../../code/cosmology/screen_coherence/level202_gravimeter.json) · [Instrument ancestry](../../../../../../code/cosmology/screen_coherence/LEVEL202_GRAVIMETER.md)

The lepton experiment re-prepares the material to one load per port except for the declared vacancy and excess ports. It supplies unit-filled exterior spectators and the row-11 blank private degree references. The live links and written addresses are taken from the strict replay. Preparation arms fix all written addresses in either the native zero-contrast parked mode or a declared magnitude-two parity mode. The latter modes give 32 or 33 units when at least one endpoint differs from unit load and zero when both endpoints hold a unit. The replay compares all nine load columns for each mode with the native 99-dimensional generator. A native unequal write admits either fixed-parity mode with probability one half in a separate single-collar read. The search is conditional on the specified prepared modes across the component. It does not infer that the earlier strict realization happened to prepare one of the three complete collar words.

Two simulated stations compare one sharp vacancy or neutral-pair launch to the independently prepared filled-reference arm, using coherent Ramsey comparisons at waits 1/1024 and 1/512. The terminal sign reads the imaginary quadrature, so its initial slope gives the same-host energy centroid. Each station records 16,777,216 starts per wait, including both output signs. The sparse evolution is independently checked by an integer-based Taylor enclosure of the phase amplitude. The saved confidence intervals propagate finite count uncertainty over all 36 detector bins and bound the finite-wait bias. For example, in the even arm at wait 1/1024 the chosen neutral source gives 9,089,837 and 9,091,430 plus readings, with centroid estimates 85.599 and 85.794 and simultaneous half-width 2.044. Its sharp-word centroid is 85.5. This is a measurement of the named preparation, not a sharp-energy assignment to individual launches. [Independent same-clock energy transfer comparison](../level_transfer/README.md)

## Exact energy and inventory exclusions

All energies below are in native exchange units above the separately prepared filled host for the relevant arm. The matrices are represented in integer half-units. The experiment checks each sparse row independently by summing the native bond columns over the union of contacts at changed loads. For either sector, each spectral line is between the smallest diagonal minus off-diagonal row sum and the largest diagonal plus off-diagonal row sum. These are whole-chamber bounds on every spectral line, including degenerate lines and ones that a particular launch rarely reaches.

| Collar arm | Full vacancy envelope | Maximum vacancy drop | Neutral-pair floor | Minimum shortfall for one pair | Minimum shortfall for two independent pairs |
| --- | ---: | ---: | ---: | ---: | ---: |
| Parked zero contrast | [24, 54] | 30 | 64 | 34 | 98 |
| Conditioned even | [32, 77] | 45 | 80 | 35 | 115 |
| Conditioned odd | [32, 78] | 46 | 80 | 34 | 114 |

If an energy-preserving transfer converts a charged level to another charged level on the same clock, the daughter plus independently formed outgoing products must have the parent energy. The measured apparatus and exact envelopes give nonoverlapping input and output energy ranges for all one-vacancy drops and both product menus in the table. Therefore the energy-preserving transfer matrix elements vanish on those menus. The native free generator additionally preserves the separate zero-, one- and double-load counts on all 99 local columns, which already excludes forming a fresh material pair from a lone vacancy. The energy comparison closes the stated shell test independently of that inventory selection rule. A charged parent that already carries more material, an outgoing excitation of another kind or work on the detectors has its own comparison. [Finite stationary transfer implication](../daughter_shell/EnergyShell.lean) · [Independent native inventory witness](../neutral_ejecta/README.md)

## The seeded compact-parent extension

The next search supplies one extra vacancy and one excess with the charge. It enrolls all 9,900 sharp two-vacancy/one-excess words that are contained in one of the 15 reached owners. Their energy means and variances are exact local sums. The two independent daughter spectra span at most the sum of the charge and neutral ceilings. That sum is 192 units in the parked arm, 261 in the even arm and 264 in the odd arm. No parked centroid exceeds its ceiling. In each conditioned arm 22 centroids exceed it. The hottest even and odd sources have means 270 and 273 with variance 3 in squared units. The one-sided variance inequality puts at least 27/28 of each of those sharp sources above its independent daughter ceiling. This constrains their spectral weight even though a sharp address preparation does not pick an individual parent line. The remaining dressed spectrum and same-event two-product spectral read are open.

## Replay

From the RER root, using the simulator environment with NumPy, SciPy and Numba, run the command below. The replay verifies the stored address lists, energy and row checks, counts and numerical cross-checks.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONPATH=../oph-model-sim:. \
  ../oph-model-sim/.venv/bin/python -B -W error \
  -m model.candidate_laws.interval_echo.openwave.row_11_spectrum.settled_pair_search.measure
```
