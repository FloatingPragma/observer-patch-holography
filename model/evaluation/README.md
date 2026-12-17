# Scoring the law

[evaluate.py](evaluate.py) scores the reciprocal seam law. It runs the live checks of the cell and the seam rule, reads
the law's [assessment](../candidate_laws/reciprocal_seam_v5/assessment.json), verifies that every evidence path
exists, and writes the law's [EVALUATION.json](../candidate_laws/reciprocal_seam_v5/EVALUATION.json) and
[SCORECARD.md](../candidate_laws/reciprocal_seam_v5/SCORECARD.md).

```sh
python -m model evaluate                  # print the scorecard
python -m model evaluate --criterion G2   # the requirement, grade and evidence of one row
python -m model evaluate --write          # regenerate EVALUATION.json and SCORECARD.md
python -m model evaluate --check          # verify them
python -m pytest -q model/evaluation
```

**The live checks.** The cell has the 12-port, 30-seam incidence of the icosahedron. Every directed seam write is a
complete family of Kraus operators on its 49 inputs at five contrasts. The booked port generator is Hermitian,
couples only ports that share a seam, commutes with the sixty rotations of the cell, and has a triplet as its first
level above the ground level. One write per gateway covers the spheres of 20, 80 and 320 cells. Every declared
parameter names its provenance and declares no mass, gauge group or space dimension.

**The assessment.** Every row names one property that OPH needs, why it needs it, its grade and its evidence, grouped
along the five parts of the story. Demonstrated: a theorem or the records establish the property on the stated domain.
Partial: a proved or recorded part and a named open link. Open: the material leaves it undecided. A grade above Open
needs evidence in the repository. Keep a cell to one or two short sentences, and link one source and, where there is
one, a stored experiment of the [Collider](https://ldc.floatingpragma.ai/v5/).

The OpenWave group keeps the 31 published criteria with their source revision. Each row holds its local grade, a
`row_review` with the reading, the next test, the source and the expected mark, and an optional stored experiment. The
OpenWave page of the experiment atlas reads these fields from EVALUATION.json. Only the OpenWave maintainers award
marks.

The program-wide status of every observable is the [observables register](../../docs/registers/OBSERVABLES.json).
