# OW-16 · Deuteron (binding + quadrupole)

**Submission preparation · scientific HOLD.** Two laboratories resolve the shape of a prepared proton-like and neutron-like face pair. Their joint phase agrees with the independently measured fragment product at every held stop. The energy inequality needed for a bound deuteron remains open.

OpenWave lists this static row under *Particle – Full Spectrum*. Its simplest test reads “m_d < m_p + m_n; the electric quadrupole moment”. The M10 scorecard records 🚧 on M10.4, Interval Echo. The research grade on the tested Mamenas–Visser preparation is **Partial**. [Official test](https://github.com/openwave-labs/openwave/blob/6112a1137702854cfc87213d30f25e3d95df664d/MODELS.md#L118) · [Standing cell](https://github.com/openwave-labs/openwave/blob/6112a1137702854cfc87213d30f25e3d95df664d/MODELS.md#L451) · [M10 specification of record](https://github.com/openwave-labs/openwave/blob/6112a1137702854cfc87213d30f25e3d95df664d/openwave/xperiments/m10_oph/research/m10_theory_canonical.md#1-specification-of-record-and-the-pin)

## What observers established

| Official clause | Finding | Evidence and boundary |
| --- | --- | --- |
| A bound p–n compound with m_d < m_p + m_n | Open | Across six geometries and three held stops, both stations find agreement with the product of separate fragment returns on all 36 comparisons. An inserted contact phase changes 13 of 18 near readings. No below-threshold rest-energy reading identifies a deuteron on this source. |
| Electric quadrupole of that bound object | Weaker | A six-tag material moment in impulse × edge² has a simultaneous 99% near-pn interval [0.59016, 0.59964]. At the far control it is [0.80267, 0.81536]. The orientation and charge reference were supplied. Establish the electric response of the compact object on the same preparation. |

The fragment theorem makes the connected return exactly zero when the coherent joint operation factorizes on the enrolled sites. An independent deposited contact phase and nonzero visibility let the same detector recover that phase. This tests this implementation’s binding interpretation. The separate six-tag shape measurement remains valid.

[Prepared fragment experiment](../../model/candidate_laws/mamenas_visser/openwave/row_16/README.md) · [Design and quadrupole reference](../../model/candidate_laws/mamenas_visser/openwave/row_16/DESIGN.md) · [Observer counts](../../model/candidate_laws/mamenas_visser/openwave/row_16/results.json) · [Finite implication](../../model/candidate_laws/mamenas_visser/openwave/row_16/FragmentRecords.lean) · [10M face census and receiver controls](../../model/candidate_laws/mamenas_visser/openwave/row_22/archive_colour_families/README.md)

## Relation to the level-202 cut

The level-202 census finds both one- and two-mark faces at 9,666,004 of 10,003,960 recorded owners. These are locations for testing the two constituent assignments. The quadrupole and joint-return measurements used level-13 face preparations. The archive gives no same-arrival deuteron threshold or electric quadrupole. [10M simulation card](../../docs/research/LSS202_DATA.md)

## Next test

Identify the constituent charge responses independently. Compare the lowest joined and separated energies on one common physical work meter while measuring the electric quadrupole of that same compact preparation. Keep the separated shape and planted-contact controls. The proposed assignment fails if the threshold overlaps zero or the electric response is absent.

The published M10 record says the earlier binding was supplied and the length fitted to the quadrupole. This preparation reports its supplied charge and length references. Both quantitative deuteron predicates still require independent measurements. [Prior M10 assessment](https://github.com/openwave-labs/openwave/blob/6112a1137702854cfc87213d30f25e3d95df664d/MODELS.md#L451)

## Replay and custody

Use RER revision `5a012463eaf8404116e509783dc16146beb2fc9f` and its declared Python dependencies. The source revision pins the law, instruments, archived results and their dependencies. The packet manifest identifies the particular inputs, proofs and evidence cited here. Run from the RER root. [Candidate source](https://github.com/FloatingPragma/observer-patch-holography/blob/5a012463eaf8404116e509783dc16146beb2fc9f/model/candidate_laws/mamenas_visser/candidate.py) · [Input manifest](EVIDENCE.sha256) · [Replay output](REPLAY.json)

```sh
LC_ALL=C shasum -a 256 -c openwave/2026-11-30-row-16-under-preparation/EVIDENCE.sha256
env OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_16 --check
.venv/bin/python -B -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_16/test_fragments.py
env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.archive_colour_families.measure
```

The current OpenWave base is `6112a1137702854cfc87213d30f25e3d95df664d`. The draft patch adds this row's proposed M10.5 task and roadmap entry. M10.5 is provisional. Reallocate the task identifier against the live roadmap if an intervening task lands. The task-only diff requests no model repin or score change. A future result filing must identify the exact law pin appropriate to that row. [Draft patch](upstream.patch) · [Draft cover](PR_DRAFT.md) · [Row checklist](CHECKLIST.md) · [Status](STATUS.json)
