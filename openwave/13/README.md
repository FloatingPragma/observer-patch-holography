# OW-13 · Can the three groups separate?

**HOLD · Local Partial · Expected ⚠️ on Reciprocal Seam.** The official [M10 cell](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#oph-m10) is 🚧 on Interval Echo. No filing or pin change is requested.

Separating the three groups while keeping their exchange signal costs more field work in both preparations. When the observers instead record each charge, the signal disappears. With a fixed probe, 11 of 81 neutral records resist the controller's attempts to separate the groups. All 81 positive records have an exit. The comparison leaves open the physical identity of the quarks and stability against all breakup channels.

[Draft and mathematics](PR.md) · [Illustrated experiment](https://floatingpragma.ai/experiments/reciprocal-seam-row-13.html) · [Scientific reviews and limits](REVIEW.md)

## Reproduce from the repository root

Use Python 3.11 or later. These commands verify the package, recompute its results offline and check that altered evidence fails.

~~~sh
python3 -I -B openwave/13/manifest.py
python3 -I -B openwave/13/headline.py
python3 -I -B openwave/13/test_checks.py
~~~

The second command reconstructs the exchange graph and score loss for each charge class, rounds the field bounds outwards and checks the disconnection paths and price inequalities. The reported margins exceed **0.01302639** and **0.00412763**. Blocked records with fixed and mobile probe number **11 and 6** for neutral, **0 and 0** for positive. The [method](METHOD_NOTE.md) lists what the short check takes from the [source receipts](SOURCE_INPUTS.json). [Local manifest](MANIFEST.sha256) · [Execution record](RECEIPT.json)

For the independent exchange calculation and the full sharp-disclosure replay, use the [Level 1 observations](https://github.com/FloatingPragma/observer-patch-holography/blob/610208373a89abb7a8dcf758ae0a5dce16d01fe1/model/candidate_laws/reciprocal_seam/RUNS.md#local-data-and-collider) of `20261203-electric-seams-v1`. Set `ARCHIVE` to the release's `observations` directory. The five unit tests use the committed sphere extract offline. These Python commands use the model environment with NumPy, NetworkX, SciPy and SymPy.

~~~sh
row=model.candidate_laws.reciprocal_seam.openwave.row_13
python3 -B -m "$row.contrast_floor.audit" --archive "$ARCHIVE"
python3 -B -m "$row.unconditional_breakup.measure" --archive "$ARCHIVE"
python3 -B -m unittest "$row.unconditional_breakup.test_breakup"
(cd Lean && lake env lean -j1 -DwarningAsError=true ../openwave/13/Score.lean)
~~~

## Evidence and filing status

[Design and choices](DESIGN.md) · [Criterion](CLAUSES.md) · [Premises](PREMISES.md) · [Controls](CONTROLS.md) · [Candidate](PIN.md) · [Cell draft](CELL.md) · [Checklist](CHECKLIST.md)

The [8 December packet](../../model/candidate_laws/reciprocal_seam/openwave/row_13/submission_preparation/contrast_exchange/README.md) concerns a separate continuous contrast generator. Its [original tree](https://github.com/FloatingPragma/observer-patch-holography/tree/e8ec9fe51ffcbcddf082ac12dc8128b13e9aa693/openwave/13) preserves its original relative links and checksums.
