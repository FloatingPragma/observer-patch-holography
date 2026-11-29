# Calorimetry on the same product released by the parent

OpenWave lists OW-09 as 🚧 on the pinned Interval Echo candidate. **Mamenas–Visser OW-09 remains locally Partial and on HOLD for filing.** On a supplied conserving decay apparatus, the product left by a falling charged tag can raise a second charged clock by the released energy. The first successful probe exhausts that full energy deposit. The experiment identifies a transferable decay product at its source socket. Its individual electric charge, rest mass and particle count remain open. [Official row](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#L444) · [Protocol and choice ledger](DESIGN.md) · [Source records and computed probabilities](results.json)

The donor starts in the middle charged level with an empty reservoir. Its charged-tag read leaves the actual reservoir in place. Two fresh lowest-level charged probes interrogate that reservoir in sequence. Only the final observer reads its energy slot. Each instrument also records refusals and stops further service after a refusal. All probabilities below include every launch. A and B are independent simulated draws of 524,288 launches per setting from those computed laws. The instruments share one reservoir socket. The service gives no spatial flight measurement.

| Chart, exposure and receiver setting | First probe rises | Second probe rises | Both rise | A / B draws with either rise |
| --- | ---: | ---: | ---: | ---: |
| L12 donor, L12 probes, 192 | 4.09883% | 3.24372% | 0 | 38,303 / 38,414 |
| L13 donor, L13 probes, 192 | 4.09865% | 3.24360% | 0 | 38,630 / 38,538 |
| L13 donor, both probes L12, 192 | 0 | 0 | 0 | 0 / 0 |
| L13 donor, L12 first and L13 second, 192 | 0 | 4.09694% | 0 | 21,290 / 21,515 |
| L13 donor, L13 probes, reservoir replaced by vacuum after the donor | 0 | 0 | 0 | 0 / 0 |
| L13 donor, L13 probes, fresh line loaded before the second probe | 4.09865% | 18.73009% | 0.82978% | 115,513 / 115,376 |

On L13 the accepted parent-to-lowest probability is 20.24507%. A matched receiver clicks on 7.34225% of all starts across the two visits. The simultaneous 99% intervals from simulated draws are [7.2095%, 7.5289%] and [7.1921%, 7.5112%]. The full bank includes 39,971 and 40,345 first refusals across the three stages. The vacuum-replacement arm retains the same donor probabilities. Its paired zero readings separate information about the donor from energy actually present at the socket. Known prepared inverse absorption previously used a fresh loaded mode. Here no reload is made until the explicitly labelled sensitivity control. [Earlier source and prepared absorption](../../../../../experiments/mamenas_visser_family_measurements/family_hypotheses/charged_leptons/README.md)

## What the charged clocks establish

The two independently enrolled source gaps are 0.040164480355 and 0.040189943174 in chart energy units. Each laboratory used its own original accepted-clock tape for both preparations and compared the same reservoir grid standard across charts. The neutral-clock pilot alone spans both gaps. Under the verified conserving source rule, intersecting the neutral pilot with the observed charged loss separates the two possible input energies by at least 0.00002447 in both labs. A matching charged probe absorbs. A crossed probe stays at its lowest level. The widened receiver rule admits a mismatch up to 1/8192, restoring first-probe absorption to 4.09873% in either crossed direction. It is a changed control with an allowed off-resonant energy exchange. The sharp line selection in the conserving arm comes from the supplied energy projection.

On a surviving donor-to-daughter branch, the middle tag and vacuum communicate with just one lower-tag, nonvacuum channel. The charged-tag read leaves that channel at the socket. For a fresh probe, each conserving transition obeys ΔE = Eᵢₙ − Eₒᵤₜ. After one full-gap up-click the remaining reservoir is vacuum. More generally, two recorded up-clicks would cost at least the sum of the receivers' independently measured gap lower bounds. On all four chart arrangements that exceeds the donor upper bound by at least 0.0401376. Positivity of the final reservoir rules the record out at any exposure. This establishes the one-deposit conclusion at the resolution of the supplied clocks. A second material load makes the exact same observers report two up-clicks, 4,320 and 4,269 times on L13. [Finite energy implication](../../../../../experiments/mamenas_visser_family_measurements/family_hypotheses/charged_leptons/ColdDaughter.lean) · [Sequential budget and uncertainty proof](Recapture.lean)

The 96- and 384-exposure matched L13 runs give 0.58219% and 50.67379% with either probe activated. The all-exposure proof concerns the exclusion of two full deposits. The one-click yield changes with the local clock and the inherited coherent coupling. These yields do not establish an irreversible lifetime.

## Why an individual neutrino remains open

A single massive neutral product at rest, two massless neutral products, two massive neutral products and two oppositely charged massive products all realize the measured deposit. Represent each reservoir label by its corresponding orthogonal product configuration and transport each original instrument to those configurations. Every update and final read then commutes with this representation. The branch-word theorem proves equality for complete tandem transcripts, including refusals and off-resonance controls on the same mode alphabet. The charge and momentum carried by individual constituents differ. Thus even the single-deposit and zero-double-click observations cannot distinguish those four alternatives. The same limitation applies to individual weak ejecta in OW-24. [Explicit on-shell completions](../../observer_metrology/decay_products/README.md) · [Finite record-preservation theorem](Recapture.lean)

The OPH electroweak dictionary would force zero photon current from the individual weak isospin and hypercharge responses in its neutral doublet slot. The mass-shell bound would turn same-product energy and momentum intervals into a rest-mass bound. This source supplies charged-level services, an auxiliary selector, a prescribed weak vertex, a single common reservoir and three resonant modes expressly added from the known charged gaps. Its original grid suppresses all passive decays. Establishing the current or momentum premise on this specific ejectum is still needed for those inferences. The independently measured phase standards here are in the source's chart units. [OPH current dictionary](../../../../../../Lean/Screen/NeutralCurrentDictionary.lean) · [Finite same-product mass bound](../../observer_metrology/decay_products/ProductRecords.lean)

## Replay

From the repository root, the first command reconstructs the booked native words and complete passive channels. It uses NumPy, SciPy and the original charged-source modules. The second recomputes all 220 nonzero transcript probabilities by updating two complex amplitudes at each booking. It uses Python's standard library and two previously archived input receipts, sharing no producer functions. The largest absolute difference is 1.19 × 10⁻⁷ using the archived eleven-decimal complex returns. Neither calculation is a physical laboratory trial or a platform-side review.

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.row_09.recapture --check
python3 -B model/candidate_laws/mamenas_visser/openwave/row_09/recapture/verify.py
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_09
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_09/recapture/Recapture.lean)
```
