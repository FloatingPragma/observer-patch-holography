# Candidate repair laws

## Hush and Unison

Both candidates pair load repair with a field detector. The timing of the readings matters. A measurement after cooling and a forecast made while loads are changing answer different questions.

| Candidate | Where to start | What to check |
| --- | --- | --- |
| **Hush** | [Hush results](hush/README.md) · [Law](hush/law.py) · [Memory](hush/memory.py) · [Readings](hush/records.py) · [Approximate coin statistics](hush/coins.py) | Which measurements occur during settling, and which require a fresh preparation or release? |
| **Unison Rise** | [Settlements and ten premises](unison_rise/README.md) · [Whole quiet history](unison_rise/JOINT.md) · [Two observers](unison_rise/BALL.md) | Which field measurements and echo times can each observer predict? How much of the growing survey is fixed by their common records? |
| **Unison** | [Unison Arc](unison/round_screen/README.md) · [Records and forecasts](unison/README.md) · [Premises](unison/PREMISES.md) · [Two channels](unison/channels/README.md) | Can an observer predict later readings from the reports already delivered? Do the same histories fix a common scale for the two channels and an independent clock? |

A field fit has a stated preparation, clock, class of measurements and error. To identify a physical de Sitter geometry, observers must also be able to distinguish it from alternatives using independently calibrated comparisons. That step remains open.

The Hush coin sampler models pair averages with Gaussian errors. It cannot serve as a journal of the individual coin outcomes. Unison’s active pointer records can be replayed, with a separate question of which quantum interpretation they support.

## Other constructions

| Candidate | Starting point |
| --- | --- |
| [Cadence](cadence/SPEC.md) | [Settling and acquisition](cadence/engine.py) · [Decoder](cadence/decoder.py) · [Replay](cadence/replay.py) |
| [Phase Ledger](phase_ledger/README.md) | [Law](phase_ledger/SPEC.md) · [Experiment record](phase_ledger/receipt.json) |
| [Paired Seam](paired_seam/README.md) | [Preparation from one home](paired_seam/polarization/gauged/energy/settling/README.md) · [Vacancy transport with a monitored exterior](paired_seam/polarization/gauged/energy/settling/movement/ring/README.md) |
| [Chime](chime/README.md) | [Comparison circuit](chime/SPEC.md) · [Field limit](chime/FIELD.md) |
| [Chime II](chime_v2/README.md) | [Independent record check](chime_v2/WITNESS.md) · [Finite depth test](chime_v2/BAND.md) |
| [Reciprocal Seam v5](reciprocal_seam_v5/README.md) | [Reference specification](reciprocal_seam_v5/SPEC.md) for the model command line |

Cadence and Phase Ledger include experiments with additional preparations. In Cadence the finite Level 0 truncation, the Level 2 Gaussian field experiment and the Level 3 relay have separate domains. The [raw recordings](cadence/records/MANIFEST.json) support replay of the reported comparisons. See the [transfer argument](cadence/TRANSFER_BOUND.md) for the assumptions relating the finite registers to the Gaussian calculation. A common physical clock remains a separate question.

Results belong to the law, measurement protocol and preparation that produced them. An entry here records a candidate for study. It confers no benchmark grade.

## Archives

[Reciprocal Seam v6 with its last local experiments](https://github.com/FloatingPragma/observer-patch-holography/tree/archive-reciprocal-seam-v6-2026-12-18/model/candidate_laws/reciprocal_seam_v6) · [Earlier candidates](https://github.com/FloatingPragma/observer-patch-holography/tree/archive-2026-12-17/model/candidate_laws)
