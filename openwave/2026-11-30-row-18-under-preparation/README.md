# OW-18 · Mesons (π, K)

**Submission preparation · scientific HOLD.** The LSS face census finds sites for a colour-pair test. A planted trace pair passes at the detector. Neither the ordinary preparation nor the separate heavy–light spectroscopy identifies a pion, a kaon or a strange decay.

OpenWave lists this static row under *Particle – Full Spectrum*. Its simplest test reads “π/K states; strange decays (Λ⁰ → p + π⁻)”. The M10 scorecard records 🚧 on M10.4, Interval Echo. The research grade on the tested Mamenas–Visser preparation is **Open**. [Official test](https://github.com/openwave-labs/openwave/blob/6112a1137702854cfc87213d30f25e3d95df664d/MODELS.md#L120) · [Standing cell](https://github.com/openwave-labs/openwave/blob/6112a1137702854cfc87213d30f25e3d95df664d/MODELS.md#L453) · [M10 specification of record](https://github.com/openwave-labs/openwave/blob/6112a1137702854cfc87213d30f25e3d95df664d/openwave/xperiments/m10_oph/research/m10_theory_canonical.md#1-specification-of-record-and-the-pin)

## What observers established

| Official clause | Finding | Evidence and boundary |
| --- | --- | --- |
| Pion and kaon states | Open | On the 10M retained product comparison the native pair fidelity is at most 0.34413, versus at least 0.99254 for a supplied trace pair, at simultaneous confidence on the sampled panels. A separate powered heavy–light source predicts a held bottom splitting of 98.690/98.691 MeV/c², versus 87.21 MeV/c² in that study. Those tested occupations were assigned to D/B channels. |
| Strange decay Λ⁰ → p + π⁻ | Absent on the tested preparations | The booked work detector has zero native depletion in 3,407,872 attempts per lab across the tested sector-pair sources. Its powered contact produces depletions. No independently identified Λ⁰ parent and coincident proton and negative pion daughters were recorded. |

On the registered product input with only posted single-port turns, product preservation bounds the exact trace-pair fidelity by 1/3. The finite heavy–light rectangle theorem separately identifies the mixed energy difference of the calibrated source. Neither implication assigns light flavour to the received pair.

[10M enrollment, original clicks and planted controls](../../model/candidate_laws/mamenas_visser/openwave/row_22/archive_colour_families/README.md) · [10M assay receipt](../../model/candidate_laws/mamenas_visser/openwave/row_22/archive_colour_families/records.json.gz) · [Native work-meter outcomes](../../model/candidate_laws/mamenas_visser/openwave/row_24/README.md#ow-18) · [Heavy–light assignment and held split](../../model/candidate_laws/mamenas_visser/openwave/observer_metrology/mesons/README.md) · [Fine gap counts](../../model/candidate_laws/mamenas_visser/openwave/observer_metrology/mesons/results.json) · [Finite rectangle theorem](../../model/candidate_laws/mamenas_visser/openwave/observer_metrology/mesons/MesonRectangle.lean)

## Relation to the level-202 cut

The face inventory covers 200,079,200 faces at 10,003,960 recorded owners. Detector comparisons were reconstructed for four certified owners (42 simulated station panels). The replay regenerates the 96,000 original click bits on that excerpt. The held census comes from the published receipt; a raw-data census rerun needs the original topology and sector words. [10M simulation card](../../docs/research/LSS202_DATA.md)

## Next test

Preselect light constituent pairs by electric and conjugate colour response without using masses. Test native production and propagation or a resolved resonance. Establish two distinct π/K channels with independent flavour or decay readers, then count a neutral strange parent giving a tagged proton and negative pion on the same decay, including rejected and unassigned daughters.

The earlier published OPH construction used the charged kaon and Lambda as inputs and had no decay amplitude. The heavy–light rectangle and planted pair controls assess different preparations. They give no validation on the physical light channels. [Prior M10 assessment](https://github.com/openwave-labs/openwave/blob/6112a1137702854cfc87213d30f25e3d95df664d/MODELS.md#L453)

## Replay and custody

Use RER revision `5a012463eaf8404116e509783dc16146beb2fc9f` and its declared Python dependencies. The source revision pins the law, instruments, archived results and their dependencies. The packet manifest identifies the particular inputs, proofs and evidence cited here. Run from the RER root. [Candidate source](https://github.com/FloatingPragma/observer-patch-holography/blob/5a012463eaf8404116e509783dc16146beb2fc9f/model/candidate_laws/mamenas_visser/candidate.py) · [Input manifest](EVIDENCE.sha256) · [Replay output](REPLAY.json)

```sh
LC_ALL=C shasum -a 256 -c openwave/2026-11-30-row-18-under-preparation/EVIDENCE.sha256
env OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.observer_metrology.mesons --check
.venv/bin/python -B -m pytest -q model/candidate_laws/mamenas_visser/openwave/observer_metrology/mesons/test_mesons.py
env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.archive_colour_families.measure
```

The current OpenWave base is `6112a1137702854cfc87213d30f25e3d95df664d`. The draft patch adds this row's proposed M10.5 task and roadmap entry. M10.5 is provisional. Reallocate the task identifier against the live roadmap if an intervening task lands. The task-only diff requests no model repin or score change. A future result filing must identify the exact law pin appropriate to that row. [Draft patch](upstream.patch) · [Draft cover](PR_DRAFT.md) · [Row checklist](CHECKLIST.md) · [Status](STATUS.json)
