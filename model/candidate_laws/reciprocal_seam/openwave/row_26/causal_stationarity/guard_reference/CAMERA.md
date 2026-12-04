# What the two birth owners can predict from a shared earlier contact

On the Level 202 face camera, two pairs of observers each record a birth. Each pair can tell which end supplied the double. If the pairs compare only whether both births occurred, the two smaller-address ends of the nearest shared-guard example agree on who supplied the double with probability **6/11**. Each end separately has probability **1/2** of having supplied it. Two other, disjoint pairs contact opposite ends through their common earlier owner. The same calculation predicts **5/11** agreement in the smaller-address convention for each pair. The exact probabilities describe fresh independent preparations on the archived enrollment and service order. The original archive records one outcome per contact. [Camera and observer 0 receipt](camera.json)

The release is `20261203-electric-seams-v1`, preparation `level202-r3000`, seed 2026120202, electric shot zero. The run manifest SHA-256 is `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Addresses below are native offsets on that run. Service rank orders contacts at a given owner. Observer 0's journal versions order incoming records. [Public manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level202-r3000/manifest.json) · [Published face camera](https://ldc.floatingpragma.ai/LSS/data/player-electric/face.json)

## What survives the earlier comparisons

On the nearest example, owners 1597173349 and 1597173351 compare their stocks at rank six. Owners 1597173354 and 1597173365 do so at rank eight. The earlier guard contacts can be recovered in full from the three local service slots of each owner. Follow every enrolled contact of either participant that precedes the contact under study. Repeat at its two ends. A missing earlier endpoint disqualifies the aperture. Equal ranks only occur on disjoint services in these histories.

| Rank | Owners in the registered comparison | What the original owners read |
|---:|---|---|
| 4 | 1597173349 and 1597173370 | Two doubles, quiet |
| 5 | 1597173349 and **1597173357** | Double and single, quiet |
| 6 | 1597173349 and 1597173351 | Double and vacancy, birth |
| 7 | 1597173354 and **1597173357** | Double and single, quiet |
| 8 | 1597173354 and 1597173365 | Double and vacancy, birth |

Let a word's bit be one when the smaller-address endpoint of that birth supplied the double. A birth requires one vacancy and one double in a fixed order. Five of the seven equally weighted preparation slots give a single. The private guard at 1597173370 has six slots that let the first birth survive. For either word 00 or 11, the common owner 1597173357 also has six slots that let both births survive. For 01 or 10 it must be single and has five slots. Hence the counts for 00, 01, 10 and 11 are **36, 30, 30, 36** among all **117,649** six-owner preparations. Exactly 132 produce both births. The remaining preparations stay in the denominator. The two selected birth receipts force the earlier contacts to have been quiet. The ensemble sum requires no access to those earlier guard flags. [Likelihood evaluator](inference.py) · [Independent replay of all sharp transitions](test_camera.py)

The two later examples use the same rule with the common guard on the opposite end of one birth. In the first of them the private guard has six allowed slots. In the last there is no such guard. This yields the predicted reversal and accounts for both denominators. For comparison, the earlier two-collar and cofacial experiments picked their births independently for field and work measurements. The original pair has disjoint earlier histories, and the cofacial rank-three contact sees a single from the first birth on every double-birth preparation. Both give a uniform word law. All rows use ascending address within each birth, including the second cofacial birth. [Earlier two-collar fixture](../../../row_19/TWO_COLLAR_SOURCE.md) · [Cofacial fixture](../../../row_19/cofacial-work.json)

| Aperture | Counts for 00, 01, 10, 11 | All preparations | Original word | Original left-end electric transfers in thirds of e |
|---|---|---:|---|---|
| Earlier births at ranks 10 and 20 | 1,548, 1,548, 1,548, 1,548 | 5,764,801 | 00 | −3, −3 |
| Earlier cofacial births at ranks 2 and 5 | 6, 6, 6, 6 | 16,807 | 00 | 0, 0 |
| Common owner 1597173357 | 36, 30, 30, 36 | 117,649 | 11 | +3, 0 |
| Common owner 1597169946 | 30, 36, 36, 30 | 117,649 | 11 | 0, +3 |
| Common owner 1597175094 | 5, 6, 6, 5 | 16,807 | 10 | 0, 0 |

The common-owner search is exploratory. It starts with all 428 births with both ends in the 10,210-owner camera. Of these, 417 have every required earlier contact in view. We took every disjoint pair for which each earlier contact joins a birth endpoint to an outside owner before that endpoint's birth, exactly one outside owner contacts both births, and each other outside owner contacts a single endpoint once. Three pairs qualify. Sorting by maximum native ring of the four formation endpoints puts the six-owner worked example first. This criterion limits the population to which the counts apply. The two further examples test the conditional prediction for different endpoint attachments on the same realization.

## The record at observer 0

The original observer at offset 1597151118 receives the common owner's opening load on its ordinary journal. All three common owners report **one**, arriving at local versions **53, 89 and 63** respectively, each at ingress slot zero. At the nearest aperture observer 0 also receives the four formation-end opening loads in address-pair order at versions 54, 55, 52 and 53. They read 2, 0, 2 and 0. Both endpoints' reciprocal service readings establish the two births. The first-origin journal itself carries the sharp opening loads. [Deposited central receiver journal](../../../../runs/level202-r3000/level202-central-journal.npz) · [Local comparisons and journal entries](camera.json)

Keeping the common owner's opening **single** while withholding the birth signs leaves 30 preparations of each word at the first aperture. An opening vacancy leaves six preparations of 00. An opening double leaves six preparations of 11. Summing over the three possible readings returns the measured-interface weights 36, 30, 30, 36. If observer 0 keeps the four endpoint openings too, those readings already identify the word for the doubly heralded trial. These predictions identify which records change the conditional law. The proper area, volume and gravitational response of a decoded region still require their own calibrated comparison.

## Replay

The compact receipt contains all three local slots of the 30 owners used in the five histories. The default verification replays them against every named owner's original opening record in the full deposited journal. Supplying the public camera repeats the selection of all qualifying pairs. The optional public check verifies the run manifest, uses bounded byte ranges for the original addresses, enrolled neighbors and reverse slots, primary records and ranks, electric records and reporting-core flags. The independent enumeration test derives its nine sharp transitions from all 49 detailed input columns of the current native electric write.

```sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.causal_stationarity.guard_reference.camera --verify
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.causal_stationarity.guard_reference.camera --camera /path/to/face.json --public-ranges --verify
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_26/causal_stationarity/guard_reference/test_camera.py
```
