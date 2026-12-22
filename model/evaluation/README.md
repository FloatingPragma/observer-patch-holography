# Shared evaluation checks

[Duet's evaluator](../candidate_laws/duet/evaluate_law.py) uses the [shared checks](evaluate.py)
to verify its evidence and generate `EVALUATION.json` and [the scorecard](../candidate_laws/duet/SCORECARD.md).
For [Unison Spindle](../candidate_laws/unison_spindle/README.md), `python -m model` settles its stored runs again
and compares them with the records.

```sh
python -m model.candidate_laws.duet.evaluate_law --check
python -m pytest -q model/evaluation
```

**The live checks** (`carrier_checks`, `parameter_check`). The cell has the 12-port, 30-seam incidence of the
icosahedron. Every directed seam write is a complete family of Kraus operators at five contrasts. The booked port
generator is Hermitian, couples only ports that share a seam, commutes with the sixty rotations of the cell, and has a
triplet as its first level above the ground level. One write per gateway covers the spheres of 20, 80 and 320 cells.
Every declared parameter names its provenance and declares no mass, gauge group or space dimension.

**The rows** (`check_row`, `check_source`). Every row names one property that OPH needs, why it needs it, its grade and
its evidence. Demonstrated: a theorem or the records establish the property on the stated domain. Partial: a proved or
recorded part and a named open link. Open: the material leaves it undecided. A grade above Open needs evidence in the
repository, and every evidence path, line range and Markdown heading must exist. An OpenWave row carries a `row_review`
with the reading, the limit, the source and the expected mark. Only the OpenWave maintainers award marks.
