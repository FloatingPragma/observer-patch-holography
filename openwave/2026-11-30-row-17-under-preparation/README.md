# OW-17 · Nuclear structure (levels, halos)

**Submission preparation · scientific HOLD.** Prepared sources produce measurable daughter coincidences, paired levels and fragment thresholds. Independent isotope identities, intrinsic nuclear binding and the spontaneous halo daughter clock remain open.

OpenWave lists this both row under *Particle – Full Spectrum*. Its simplest test reads “binding curve, levels, halo-nuclei lifetimes”. The M10 scorecard records 🚧 on M10.4, Interval Echo. The research grade on the tested Mamenas–Visser preparation is **Partial**. [Official test](https://github.com/openwave-labs/openwave/blob/6112a1137702854cfc87213d30f25e3d95df664d/MODELS.md#L119) · [Standing cell](https://github.com/openwave-labs/openwave/blob/6112a1137702854cfc87213d30f25e3d95df664d/MODELS.md#L452) · [M10 specification of record](https://github.com/openwave-labs/openwave/blob/6112a1137702854cfc87213d30f25e3d95df664d/openwave/xperiments/m10_oph/research/m10_theory_canonical.md#1-specification-of-record-and-the-pin)

## What observers established

| Official clause | Finding | Evidence and boundary |
| --- | --- | --- |
| Binding curve | Weaker / failed tested mapping | Two independent stations find that a prepared lower-edge pair separates at the same constituent energy. The largest tritium pulse value after a deuterium calibration is 6.333658 MeV and recurs for several inventories. This driven pulse does not set their nuclear binding curve. |
| Nuclear levels | Weaker | On an enrolled two-colour dimer the surviving daughter identifies one of two clock gaps carried to a cold receiver. Independent spectroscopy and material identity are needed to assign them to isotope excitation levels. |
| Halo-nuclei lifetimes | Open | At eight ready contacts an exterior coherent donor gives 231,449 and 232,243 charge exits in banks of 2,097,152 original prepared nuclei. With the donor parked the ordinary source yields zero. The induced daughter is scalar under the chosen triplet chart, which fails the proposed ground-state lithium-6 spin assignment. This waiting clock measures the driven reaction. |

The calibrated one-visit emission and stable cooling imply the first-emission law for the enrolled dimer. The finite threshold construction exhibits a route from the joined to the separated lower edge at the same measured energy. The measured exterior charge transfer with a coherent donor preserves the colour witness with simultaneous 99% lower fidelities of 0.998915 and 0.998918. Each implication applies to its own source.

[Material daughter records and parked controls](../../model/candidate_laws/mamenas_visser/openwave/row_17/material_daughters/README.md) · [Raw daughter counts](../../model/candidate_laws/mamenas_visser/openwave/row_17/material_daughters/RESULTS.json) · [Finite daughter and spin inference](../../model/candidate_laws/mamenas_visser/openwave/row_17/material_daughters/PROOF.md) · [Independent lower-edge audit](../../model/candidate_laws/mamenas_visser/openwave/review_packets/row_17_physical_audit/README.md) · [Cold-receiver levels](../../model/candidate_laws/mamenas_visser/openwave/row_17/daughter_spectroscopy/README.md) · [Transfer and energy implication](../../model/candidate_laws/mamenas_visser/openwave/row_17/daughter_spectroscopy/DaughterRecords.lean) · [Finite pair bands](../../model/candidate_laws/mamenas_visser/openwave/row_17/PairRecords.lean)

## Relation to the level-202 cut

These numerical nuclear results are separate small prepared experiments. The 10M sector-word archive can enroll sites for constituent readers. A sector inventory alone does not measure nuclear excitation energies, daughter identity or a physical lifetime. [10M simulation card](../../docs/research/LSS202_DATA.md)

## Next test

Enroll parent and daughter species without using target energies or lifetimes. Compare each identified parent with its freely separated fragments and record its intrinsic level spacings. On an identified halo parent, count unforced decay to the identified daughter per original start, including censored launches, on an independently calibrated clock.

The published M10 cell records that a prior calibrated triton construction misses held helion and alpha masses. The present audit retains the tested thresholds, daughter spin and stopped cohorts, and supplies no new independently identified isotope binding curve. [Prior M10 assessment](https://github.com/openwave-labs/openwave/blob/6112a1137702854cfc87213d30f25e3d95df664d/MODELS.md#L452)

## Replay and custody

Use RER revision `5a012463eaf8404116e509783dc16146beb2fc9f` and its declared Python dependencies. The source revision pins the law, instruments, archived results and their dependencies. The packet manifest identifies the particular inputs, proofs and evidence cited here. Run from the RER root. [Candidate source](https://github.com/FloatingPragma/observer-patch-holography/blob/5a012463eaf8404116e509783dc16146beb2fc9f/model/candidate_laws/mamenas_visser/candidate.py) · [Input manifest](EVIDENCE.sha256) · [Replay output](REPLAY.json)

```sh
LC_ALL=C shasum -a 256 -c openwave/2026-11-30-row-17-under-preparation/EVIDENCE.sha256
.venv/bin/python -B model/candidate_laws/mamenas_visser/openwave/row_17/material_daughters/headline.py
env OPENBLAS_NUM_THREADS=1 .venv/bin/python -B model/candidate_laws/mamenas_visser/openwave/row_17/verify.py
(cd model/candidate_laws/mamenas_visser/openwave/review_packets/row_17_physical_audit && ../../../../../../.venv/bin/python -B verify_manifest.py)
(cd model/candidate_laws/mamenas_visser/openwave/review_packets/row_17_physical_audit && ../../../../../../.venv/bin/python -B replay.py)
```

The current OpenWave base is `6112a1137702854cfc87213d30f25e3d95df664d`. The draft patch adds this row's proposed M10.5 task and roadmap entry. M10.5 is provisional. Reallocate the task identifier against the live roadmap if an intervening task lands. The task-only diff requests no model repin or score change. A future result filing must identify the exact law pin appropriate to that row. [Draft patch](upstream.patch) · [Draft cover](PR_DRAFT.md) · [Row checklist](CHECKLIST.md) · [Status](STATUS.json)
