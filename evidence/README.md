# Evidence that must not change

[`custody/`](custody/) holds the exact bytes of every prediction frozen before its data, with the
timestamps that prove the date on the Bitcoin blockchain. `python tools/check_custody.py` checks
them all. The predictions in plain words are on the
[prediction page](../docs/FROZEN_PREDICTION_LADDER.md).

The readings of the model lie with the [repair law](../model/candidate_laws/level_indexed_repair/README.md),
its [replay fixtures](../model/candidate_laws/level_indexed_repair/fixtures/README.md) and the
[public data release](https://floatingpragma.ai/experiments/) of its runs.
