# What can a finite entropy balance determine before SI calibration?

On Level 13 receiver 1,014,049, a finite simulated work reservoir recovered a compact-minus-guide energy difference of about 27 exchange units for the same charged tag. Two calibrated reservoir preparations predicted a third. This agrees with an independent phase difference of 26.9403. Within the conserved one-stock sector the entire detector suite is exactly insensitive to a common additive energy. A relative support energy is measurable. A rest energy above physical vacuum, radians per physical tick and kilograms are still separate comparisons. [Counts, predictions and conditional conversions](finite-reservoir-mass.json)

The [vacuum-threshold follow-up](VACUUM_THRESHOLD_SCAN.md) tests two gauge-singlet comparators on the same receiver. Both resolve the neutral line when a stock-changing source is supplied, but the two thresholds still share one undetermined weak–colour offset.

## Measure one tagged mode with a small bath

Use the existing compact mode and zero-current 18-port guide mode of the same charge-tagged weak preparation. The opposite band-edge guide mode is a second comparator. The three modes are projected from the two recorded chambers by their actual finite exchange operators. One stock is present in every arm. A separate three-level meter has declared energy offsets 0, 4 and 9. The controlled bath has 1,024 two-level work slots with unit gap. The number of available microstates when (k) slots are raised is (W(k)=\binom{1024}{k}).

Each replica starts on the guide ground rail and makes 160 symmetric random proposals for a different stock mode and ancillary level. A proposal leaves the combined energy fixed. It is accepted with the available microstate ratio, capped at one. This implemented detailed-balance exchange reaches the predicted finite stationary law within a numerical total-variation residual below (10^{-11}), checked from the full transition matrix. The output is directly acquired from the transition chains on 524,288 fresh simulations per setting. This is an added bath control, with declared levels for its energy conservation. It is not evidence that the native settled journal independently selects this bath. [Previous supplied canonical bath](COMPACT_THERMAL_WEIGHT.md) · [Native reference null test](NATIVE_ENTROPY_REFERENCE.md)

For two measured bins with probabilities (p_g,p_x), move a known fraction (\epsilon) from the guide bin to the tag bin. Inserting the tag gives

\[
\frac{\Delta S+D}{\epsilon}=\log\frac{p_g}{p_x}
=\log W(k)-\log W(k-d) .
\]

Here (d) is the unknown difference between the two stock modes and the two bins use the same ancillary meter value. This first equality is the exact record identity, including the finite-insertion correction. The second uses the tested reservoir model. The guide rail's odds on the 0-to-9 meter infer (k) without the tag counts. A separate held comparison on the 4-unit meter must agree before fitting the tag. We fitted the different known 2-unit guide transition and the unknown-in-the-fit compact gap. The two outer preparations train one common gap, while the third uses only its independent 9-unit meter reading to predict the tag odds. Intervals below propagate the exact binomial-odds and reference calibration bounds with simultaneous 99 percent coverage on the declared sampling model.

| Bath | Compact minus guide estimate | Joint interval | Treating reservoir temperature as constant |
|---|---:|---:|---:|
| Cooler fit | 27.089 | 26.435–27.757 | 35.224 |
| Warmer fit | 27.053 | 26.399–27.716 | 43.829 |
| Held bath | 27.007 | 26.379–27.645 | 38.336 |

The calibration from the two fits predicted held log odds 3.23348, versus 3.22170 observed in the interval 3.16869–3.27553. The smaller guide gap also predicted its held log odds. The measured reference chamber-minus-guide phase difference from a separate instrument is 26.94030. This is a correction for the finite change in reservoir temperature as it exchanges energy. It is not a fitted rest mass.

Adding (\lambda N) with the same conserved stock count (N=1) shifts the absolute energy of both rails but leaves every proposed energy difference, thermal acceptance, and recorded count law unchanged. A common reference reached by a physically calibrated different-stock-count transition could discriminate. A verified free energy–momentum mass shell on the same excitation supplies an independent path. The first option must account for work supplied by the reference and any conserved charge or stock chemical potential. A neutral preparation alone does not guarantee a physical vacuum. [Vacuum-reference counterexamples](NEUTRAL_PAIR_THRESHOLD.md) · [Existing recoil null on the bare guide](../../spacetime/DISTANCE_RECOIL.md) · [Proper-ball modular response](ENTROPY_MASS.md)

## What (P) and the Planck units contribute

The fixed point in the fine-structure paper equates the exterior coordinate ((P-\varphi)/\sqrt\pi) to the Thomson response (\alpha_{\rm Th}(P)), with (\varphi=(1+\sqrt5)/2). Both quantities are dimensionless. With the CODATA comparison value of (\alpha\), the exterior relation gives (P_{\rm C}=1.6309682094). Using that value is a calibration, not an independent prediction of the coupling. The paper's trial maps have conditional fixed points and require independent same-cell current, charged-spectrum and Thomson transport identification. The released law's measured electric direction is not a measurement of the coupling strength. [Fine-structure paper](../../../../../../markdown/fine_structure_constant_derivation.md) · [CODATA comparison](https://physics.nist.gov/cuu/Constants/Table/allascii.txt)

The physical area assignment is (a_{\rm cell}=P\ell_\star^2). An independent identification (\ell_\star=\ell_P) gives the familiar (P\ell_P^2) and the linear comparison unit (\sqrt{P}\ell_P\). The declared area-law entropy budget is (P/4\) nats per cell under that map. It is not the measured *change* in regional entropy when a tagged excitation is added. Nor is the square root automatically the radar spacing of a seam or the proper radius in the ball experiment. If an independently measured null signal crosses a path of length (\sqrt{P}\ell_P) in one tick, the tick lasts (\sqrt{P}\,t_P\approx 1.27709\,t_P), not (t_P). If a tick is (t_P\), the null signal covers (\ell_P=ct_P\) or (0.783028\) of the square-root area unit. These are two distinct, testable attachments, not two independent SI calibrations. [Clock and physical-ruler comparison](../../clocks/UNITS.md)

After a rest phase (g\) in radians per calibrated proper tick has been identified, (m=\hbar g/(c^2t_{\rm tick})\). The respective conditional factors are about (2.17643\times10^{-8}\) and (1.70421\times10^{-8}\) kg per radian per tick. The prior Planck-pulse convention uses a *booked material exposure* of (\pi/6\), not each bare version of the journal. These factors do not turn a measured confinement gap into the rest mass. A separately anchored dimensionful readout is required, even if the dimensionless pixel fixed point were proved. The OPH caesium-gap route would provide one if its dimensionless gap were calculated and identified independently on the same source. \(\alpha\) would enter the electromagnetic part of that calculation along with the required matter spectrum. [OPH physical scale ancestry](../../../../../../markdown/observers_are_all_you_need.md) · [SI defining constants](https://www.bipm.org/en/measurement-units/si-defining-constants)

Replay from the RER checkout.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.finite_reservoir_mass --verify
```
