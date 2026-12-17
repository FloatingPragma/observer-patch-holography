# The register of predictions

[`frozen_prediction_register.json`](frozen_prediction_register.json) holds every target that was
fixed before its data: the wording, the rule that decides it, and its files in
[custody](../evidence/custody/README.md). People read the
[prediction page](../docs/FROZEN_PREDICTION_LADDER.md), which quotes every frozen text word for word.
`python3 tools/check_custody.py` compares the two, confirms that no file has changed and follows every
timestamp to its Bitcoin block.

A fit to public data never becomes a prediction, and a frozen target is never edited. The claims of
the papers are in the papers: each ends with a table that says where to check every step.
