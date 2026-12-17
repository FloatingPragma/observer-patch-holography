# Claims registry

Machine-readable bookkeeping for the papers. Readers find the argument in the
[README](../README.md), the [basis](../docs/BASIS.md) and the papers; the checks
of this repository read the files here.

| File | Content |
| --- | --- |
| [`frozen_prediction_register.json`](frozen_prediction_register.json) | Every target that was fixed before its data, with its decision rule and its custody files. `python3 tools/check_custody.py` confirms that their bytes are unchanged and replays the Bitcoin proofs. The readable form is the [frozen prediction ladder](../docs/FROZEN_PREDICTION_LADDER.md). |
| [`claim_registry.yaml`](claim_registry.yaml) | One row per claim of the papers: its statement, its assumptions, the premises it uses and its evidence. `python3 tools/check_observables.py` confirms that every premise it names has a row in the [observables register](../docs/registers/README.md). |
| [`axiom_registry.yaml`](axiom_registry.yaml) | The three premises A1, A2 and A3 in fixed wording. The [basis](../docs/BASIS.md#the-three-premises) states them for readers. |

A claim holds with its stated construction, preparation and domain. A common name
transfers nothing from one construction to another. A fit to public data never
becomes a prediction, and a frozen target is never edited after its registration.
