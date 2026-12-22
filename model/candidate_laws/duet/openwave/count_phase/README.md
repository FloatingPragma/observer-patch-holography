# Can a clock be read with its calibration hidden?

**Yes for a hand held at 4 between two trips.** Home 4 counts questions and approvals. Home 1 later reports one binary answer. On 2,048 Duet releases these records give **0.0615 radians per approval** on the principal branch. An independent comparison of payments gives a log price of **0.0620 per work unit**. Their ratio is **0.992**. This compares a transition with a work unit. It leaves the absolute energy of either sign open.

This is a secondary analysis of native [Duet](../../SPEC.md) on level 0. The final law remains open. The [guided releases](../free_age/METHOD.md) and [return streams](../radar/PAIRED.md) were already public in the repository. The [plan](PLAN.md) separates the reduced test from the earlier full-history fit. No new sample or change of row standing is claimed.

[Count reader](records.py) · [Identification proof](INVERSE.md) · [Fitted clocks](infer.py) · [Later listeners](LISTENERS.md) · [Relative clocks](RATES.md) · [Report](report.py)

## 1 · Substrate

Give home 0 a double or a vacancy and home 1 its opposite. Start the hand at 0 in the lowest level and all other hands in the last upper coordinate. Give homes 0, 4 and 6 seven reserve halves and the rest six. Seams begin blank. Send the sign on three round trips between 0 and 4. After the third **crossing**, while the sign is at 4, ask face 10 a uniformly chosen 20 through 100 questions. Keep every refusal throughout. Finish with cancellation at 0 and 1, then allow ordinary offers.

The two holders identify every transfer by their shared event. Only home 4 among the participants 3, 4, 7, 8 and 17 on face 10 takes part in the remaining guided questions. One written edge cannot release a face. All face counts at 4 therefore use the same price. Nobody needs to assign elapsed time to a scheduler step.

The route, delay distribution and preparation are supplied. The records end after the first subsequent question at each endpoint. Each release reaches single loads with stable faces and permits dissemination to all homes. The interval at 4 is part of the preceding repair history. The [later comparison](LISTENERS.md) starts at settlement.

## 2a · Observer measurements and effective fields

Retain the preparation sign, the number $n$ of face questions and the number $k$ of local approvals at 4, including approvals when a partner waits. Home 1 reports $G=1$ for terminal tag 0 or 3 and zero otherwise. The reader sees no work labels, reserve values, angles, port names or scores. The earlier analysis used the [calibrated filters and the full turn sequence](../free_age/METHOD.md). Here the two approval probabilities, mixing weights and terminal response are unknown.

The delay intervals contain 123,610 questions and 105,607 approvals. The upper and lower **approval probabilities within the moving triplet**, ordered by size, fit to 0.82397 and 0.87750. Their log ratio is 0.06295. Neither component is the upper doublet used as the independent reference.

Keep one pair of consecutive opposite-sign trials out of four for scoring. Fit the other 1,536 trials. The table gives summed log probabilities of the 512 reserved tags. A higher score is better. The last two rows are secondary tests fixing the angular rate from the separate reference counts. The detector coefficients still use only the training tags.

| Phase step | Training rate | Double at 0 | Vacancy at 0 |
| --- | ---: | ---: | ---: |
| On approval | 0.06213 | −131.43 | −132.65 |
| On every question | 0.05323 | −132.18 | −137.35 |
| No accumulation | 0 | −165.44 | −168.10 |
| On approval, return reference | 0.06201 | −131.40 | −132.65 |
| On approval, free reference | 0.06309 | −131.69 | −132.67 |

The approval clock gains 5.45 nats over the fitted question clock and 69.46 over zero. Only 0.75 of the first gain comes from the double. These are scores of the fitted predictions on this split. They do not exclude every question clock. Refit on all trials to get 0.06151 per approval or 0.05216 per question. The native calculation gives 0.06250 per approval and zero phase per wait. The [inverse](INVERSE.md) separates these two increments from an ideal table of probabilities. The finite fit compares restricted clocks and does not determine two independent increments.

### How much does one half change a separate hand?

In the [four return streams](../radar/records.json.gz) compare only load and face questions while a single spare half travels. The empty sender and the holder count their own replies, including both answers on a shared question. The sender's 270,927 approvals on 277,591 questions give $p=0.975993$. The relays' 263,241 on 278,209 give $q=0.946199$. Set $b=2\log(p/q)$ in whole work units.

The reference uses the exact upper-sector projection in [the generator](../radar/generate.py). Only reserve offers can move the half. Conditional on the entire offered list and the reserve replies, the two nonpayment totals are fixed. The remaining answers are independent Bernoulli draws with probabilities determined by possession, since every quiet turn preserves the upper sector. Simultaneous 99% Clopper–Pearson intervals for the two rates give $0.05778\le b\le0.06623$ after outward rounding.

As a second check, reconstruct possession on the [eight free histories](../HOLDER_RATE.md) from local versions and transfers, with the input file reversed and prices hidden. Include the unfinished final stay. Empty homes have 612,358 approvals on 627,265 questions. Holders have 31,572 on 33,377. The scale is 0.06309 with its own 99% interval 0.05476 to 0.07174. Both stopping rules use reserve questions. This check leaves the earlier discrepancies in the number of offers per payment intact.

### Scale and uncertainty

The following are empirical 2.5% to 97.5% percentiles of [512 refits](resample.py). Resample the 1,024 opposite-sign pairs as units. Independently resample reference approvals at the estimated rates with the two denominators fixed. The bootstrap uses a coarser search. The ranges measure sensitivity to resampling in this family. They have no guaranteed simultaneous coverage.

| Reading | Full estimate | Resampled range |
| --- | ---: | ---: |
| Approval phase $\omega$ | 0.06151 | 0.05931 to 0.06677 |
| Triplet log ratio $\delta$ | 0.06295 | 0.05643 to 0.07291 |
| Return price $b$ | 0.06201 | 0.05986 to 0.06418 |
| $\omega/b$ | 0.992 | 0.945 to 1.094 |
| $\delta/b$ | 1.015 | 0.905 to 1.188 |
| $\omega/\delta$ | 0.977 | 0.860 to 1.133 |

Within the exponential rule $\delta/b$ gives the level difference in work units. Turning phase into that same unit also requires the phase conversion of the [independent transition](../free_age/PRICE_CALIBRATION.md#what-predicts-a-phase) and the small angular branch. The results are compatible with one unit. The price and phase ratios share the same records where indicated. Counting them as independent measurements would overstate the evidence.

## 2b · Observer comparison

**A change in transferable work alone cannot shift the limiting tick ratio of two fixed clock types.** In [16,385 shared meetings](RATES.md) the holder ticked at 0.96865 times the rate of the four others. The two empty groups gave a ratio of 0.99872, consistent with one. The comparison distinguishes a local price response from a differential rate between the empty groups.

As a secondary test hide each reserved sign and compare the two fitted probabilities of its observed tag at the same $n,k$. Do not pass in a trial index or use the likelihood of $k$ to select a sign. The approval model identifies 166 doubles and 156 vacancies out of 256 each. The question model does slightly better on this decision, 326 correct against 322. The zero model gets 263. This is classification on a guided triplet preparation. The [free pair test](../radar/CONJUGATES.md) uses a different sector and records.

**The first subsequent clock reading is weaker than predicted on the guided route.** On all 2,048 guided releases home 1 gives 1,687 approvals against 1,723.18 expected from its actual terminal tags. The conditional lower tail is 0.01639. In a separate free archive the same price gives 4,059 approvals against 4,058.33 expected. The [listener calculation](LISTENERS.md) keeps all price groups and gives a different prediction for two later observers. No long follow-up was sampled.

A stopped hand can accumulate a phase during local interrogation. A material oscillator and the native conditioning on waits account for this result. The test does not identify a moving proper time, a wavelength, a mass shell or an electron. In particular a common change to the assigned absolute energy of one sign and the opposite change to the other preserve the [matched bills](../radar/PARTITION.md) and the gaps here.

## Reproduction

Run from the root with the model dependencies. The first command reads all five pinned payloads. The next refits the bootstrap. The last four commands replay the original archives. The radar replay reconstructs all four projected streams and uses the full native law on the first circuit of each.

```sh
python -m model.candidate_laws.duet.openwave.count_phase.report
python -m model.candidate_laws.duet.openwave.count_phase.resample
python -m pytest -q model/candidate_laws/duet/openwave/count_phase
python -m model.candidate_laws.duet.openwave.free_age.delay
python -m model.candidate_laws.duet.openwave.free_age.release
python -m model.candidate_laws.duet.openwave.radar.paired --replay
python -m model.candidate_laws.duet.openwave.holder_rate --replay
```

[Hashes of the decompressed originals](records.py) · [Guided seed and record format](../free_age/METHOD.md) · [Return seeds](../radar/generate.py) · [Independent free seeds](../holder_rate.py)
