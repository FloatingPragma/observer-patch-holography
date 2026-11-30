# OW-02 · Electron rest energy (mass)

**Submission preparation · 30 November 2026 · HOLD.** Local evidence grade: **Partial**. Official M10 cell at the checked head: 🚧 not yet tested. [Official cell](https://github.com/openwave-labs/openwave/blob/6112a1137702854cfc87213d30f25e3d95df664d/MODELS.md#L436)

> a localized state the dynamics selects, set to 511 keV by one anchor; validated when a second quantity fixed by that anchor agrees with measurement. [Official simplest test](https://github.com/openwave-labs/openwave/blob/6112a1137702854cfc87213d30f25e3d95df664d/MODELS.md#L102)

## What the observers establish

Both stations measured a cyclic recoil on archive-derived donors. On the supplied common short-time guide a 511 keV terminal anchor gave middle estimates 105.64128 and 105.60048 MeV. Changing the guide selector changes this comparison. Separately, two 511 keV-calibrated sources gave transition readings of 1,024.39 and 1,022.54 keV, compatible at their counting precision with 1,022 keV.

Localization and a second reading on the prepared guide pass at its stated resolution. The free localized rest work of a dynamically selected source is undetermined. The separated-copy alternative is allowed: an extra energy per pair fits the same measured clock transitions, so physical additivity is also open.

### What the 10M cut contributes

In the 10M follow-up on 16 enlisted donors, neither station’s joint two-contact data resolved a zero-work downhill charged transition with two excited clear products. The original tape identified the contacts. The retained clock and cold-store preparations were supplied for the follow-up.

## Smallest remaining experiment

Enroll resting, spatially resolved sources before weighing. Use the same independently calibrated meter for empty, one-source and separated two-source preparations. Fix the one-source scale once at 511 keV. Measure the connected two-copy work, including the apparatus on every conversion, or establish the finite exact-additivity implication on that meter.

Interleave both removal orders, empty conversions and a pair-only shift. Require recovery of the injected shift. If the meter permits an undetected pair-energy offset or the preparation fails localization, a 1,022 keV transition alone cannot close the gate.

## Packet and replay

The [frozen row packet](../../model/candidate_laws/mamenas_visser/openwave/review_packets/row_02/transport_01/OW-02.zip) contains the receipts, controls, finite argument, preceding evidence and reviewed 36-item checklist. Its SHA-256 is `6109e4304fc22a8bfcde179ed284a90cfe01955b1e76f05c597db439b226bc7c`. The [evidence manifest](EVIDENCE.sha256) binds that ZIP and the additional sources at RER `5a012463eaf8404116e509783dc16146beb2fc9f`. From the root of a checkout containing this preparation, run:

~~~sh
LC_ALL=C shasum -a 256 -c openwave/2026-11-30-row-02-under-preparation/EVIDENCE.sha256
work=$(mktemp -d)
python3 -m zipfile -e model/candidate_laws/mamenas_visser/openwave/review_packets/row_02/transport_01/OW-02.zip "$work"
python3 -I -B "$work/OW-02/headline.py"
~~~

The bounded check replays saved observer records. The extracted `RECOVER.md` names the larger simulation inputs and environment. The laboratory runs, guide interventions and source-selection history retain the domains specified in their receipts. This packet uses the six-level Mamenas–Visser law, candidate.py Git blob `431b490713c40f873d7d3041a211ae3030c5b2e7`. OpenWave currently scores Interval Echo on M10.4. An eventual Mamenas–Visser result needs its own row and candidate-pin decision.

The [draft text](PR_DRAFT.md) and [exact platform diff](upstream.patch) prepare a prospective **single-row task**. Registration would document the experiment above. The award decision remains on HOLD. The patch uses the next free task ID at the recorded upstream head. If another task registers first, allocate the next available ID and re-audit the outgoing bytes. [Checklist](CHECKLIST.md) · [Replay and binding](VALIDATION.json)

## Evidence for this row

- [row_02/retained_stock/README.md](../../model/candidate_laws/mamenas_visser/openwave/row_02/retained_stock/README.md)
- [row_02/native_flight/PAIR_WORK.md](../../model/candidate_laws/mamenas_visser/openwave/row_02/native_flight/PAIR_WORK.md)
- [row_02/singleton_removal/README.md](../../model/candidate_laws/mamenas_visser/openwave/row_02/singleton_removal/README.md)
- [row_11/large_slice/lepton_search/SHORTLIST_HELD_ARRIVALS.md](../../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/lepton_search/SHORTLIST_HELD_ARRIVALS.md)
- [row_11/large_slice/lepton_search/shortlist-held-arrivals.json](../../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/lepton_search/shortlist-held-arrivals.json)
