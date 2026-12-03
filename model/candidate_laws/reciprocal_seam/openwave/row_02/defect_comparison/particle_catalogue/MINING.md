# Which screen records vary together?

Two adjacent strict seams supply a comparison at fixed footprint size. Their signed unit contributions meet on a single middle face. On the Level 13 patch, **73.07%** of paths with middle circulation of magnitude two paid above the minimum bond-work reading. Among paths with zero middle circulation, **30.57%** paid above that minimum. The corresponding fractions on the Level 202 slice are **71.67%** and **30.59%**. The minimum for either two-mark path is two half-gaps on the enrolled-bond meter, one per strict seam. [Census and strata](mining-results.json) · [Meter reconstruction](../formation_work.py)

| Complete two-seam paths | Level 13 | Level 202 |
|---|---:|---:|
| Middle face zero | 1,691 | 22,166 |
| Of these, payout above minimum | 517 | 6,780 |
| Middle face magnitude two | 1,374 | 18,065 |
| Of these, payout above minimum | 1,004 | 12,947 |

The total bond-meter payout divided by the number of forming seams is 0.741 versus 0.595 gaps on Level 13 and 0.738 versus 0.596 on Level 202, for reinforcing and cancelling paths respectively. The same direction holds within each of the formation-rank intervals 1–3, 4–10, 11–20 and 21 or higher. It also holds when comparing paths with exactly zero, one or two positively marked seams. These are two separate stratifications. Each board records one finite history. All fractions are exact counts on the named cohorts, with no assumption that nearby repairs are independent samples. [Numerators and denominators by stratum](mining-results.json)

Predict a reinforcing middle face if the total bond-work payout exceeds two half-gaps, and a cancelling middle face otherwise. That simple rule classifies 2,178 of 3,065 paths on Level 13 and 28,333 of 40,231 on Level 202. Always predicting cancellation gives 1,691 and 22,166 correct respectively. The same threshold applies on both archives. The full confusion tables retain the mistakes. This is a useful search criterion for a particular screen pattern. An energy calibration and localization experiment would be needed to associate its payout with particle mass. [Classifier and recorded distribution](mining-results.json)

## What composes?

Assign the strict seam’s signed increment to its left face and the opposite increment to its right face. Adding those contributions by native face ID reproduced **all 83,363 Level 13 and 1,105,328 Level 202 face readings**, including faces that touched three forming seams. In a two-seam footprint, 55.17% and 55.10% respectively cancelled at their shared face. The remaining two-seam footprints reinforced. Either result leaves the complete footprint's exterior signed sum zero. Different strict births can share a face while their four forming stations remain distinct. A bound composite needs a time-ordered comparison with a localized product and a way to distinguish it from superposed repair marks. [Face reconstruction](mine.py) · [Whole-component theorem](../component_boundary.lean)

## After a formation

The 43,540 Level 13 and 576,998 Level 202 strict seams have 81,999 and 1,090,072 later quiet **endpoint appointments** respectively. One enrolled service can appear at both endpoints. An extra structural relation holds throughout these archives: a seam paying **h** bond half-gaps has at least **h − 1** subsequent quiet contacts summed over its two endpoints. This bound gives a positive minimum for 10,060 and 133,384 seams. It is exact at 6,926 and 91,507 seams, including the base-payout cases with zero later contacts. The histogram includes every cell and its example ID. [Native appointment ledger](seam-readings.json) · [Bound and histogram](mining-results.json)

A second audit follows each contributing exterior port individually. Every one of the 11,161 Level 13 and 148,633 Level 202 extra half-gaps maps to a later mutually corroborated quiet return on that same port. [Native port check](work_contact_check.py) · [Exact counts and input digests](work-contact-check.json)

The meter counts the strict bond itself and additional enrolled contrasting bonds at formation. In the registered primary history loads 0 and 2 can become single, and quiet services preserve the loads. Thus an additional enrolled opposing bond could not already have been serviced while both participants still had their opposite sharp loads. The formed end is single when that exterior service comes due. This explains the observed lower bound under the sealed enrollment and settled-service assumptions. At fixed exterior loads the sharp-work reading of each quiet return is zero. A rate of maintenance expenditure per physical tick would require actual work transfers over an independently read clock interval. Book dependency rank orders appointments. [Finite operation and enrollment](../../../../coupled/coupled_run.cpp) · [Meter and rank construction](../formation_work.py)

## Three different bit readings

- The average self-information of the signed shape, sampling complete footprints uniformly within each board, is 0.551147 bits on Level 13 and 0.545762 on Level 202. A single dipole is common. A signed class seen once on Level 202 carries about 19 bits of surprisal in this sampling scheme. [Signed-class census and definition](../signed-shapes.json)
- Every endpoint sharp-load comparison gives −ln 2 nats. The ordered seam-load entropy change is −H₂(p) ln 2, where p is the fraction of positively oriented seams and H₂ is binary entropy in bits. Reconstruction from just the seam orientations agrees to the deposited rounding on every footprint. Both signs occurred within 1,781 Level 13 and 22,537 Level 202 footprints. [Apertures and references](../DATA_DICTIONARY.md)
- Of the 1,876 Level 13 and 24,619 Level 202 footprints with a third-observer Z sample, only 4 and 43 recorded both signs. A zero empirical entropy can arise from a single reading. Footprints with no Z sample have a missing value. These registers measure different distributions and acquisition procedures. [Per-board observed counts](mining-results.json)

## Reproduction

From the research checkout, rebuild or verify the finite-board mining result against the indexed catalogue.

```sh
python3 -m model.candidate_laws.reciprocal_seam.openwave.row_02.defect_comparison.particle_catalogue.mine --verify
```

The replay opens the measurement database read-only. It records the sorted input-digest manifest, every board-specific denominator, representative component IDs and the complete strata underlying each finding. The browser receives the same JSON as this research deposit. [Replay](mine.py) · [Machine-readable results](mining-results.json)
