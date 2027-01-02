# Shared evaluation checks

The [level-indexed repair comparison](level_indexed/README.md) tests when observers can recover the amount released from separate local payment records under version 0.1. The [Janus Normals comparison](../archived_laws/janus_normals/interval/README.md) tests a separate rule for recording turns. A clock calibration on one law would need independent verification on the other.

The [nine-door precision bound](universes/NINE_DOORS.md) asks how long a pulse in fixed units can give the exact wave on a trivalent network. This test of a proposed bench awards no grade.

The [angular response bound](ANGULAR_RESPONSE.md) tests whether a proposed average of independent packet counts could give the first two lensing bands. It awards no candidate grade.

The [flight time bounds](universes/FLIGHT_TIMES.md) show how much delay or clock rate must vary between two Universes readers. They give a test on the next recorded wait.

## One scorecard for every law

The [requirements](../candidate_laws/REQUIREMENTS.md#one-list-for-every-candidate) define the common tests. The [default scorecard](../candidate_laws/SCORECARD.md) repeats the exact wording and order of A1–A3, the 20 OPH consequences and all 31 OpenWave readings. Keep one assessment per law and version.

From the repository root, replace `law_folder` with an existing directory name under `model/candidate_laws/`. The first command creates its scorecard with A1–A3 and the OPH consequences open and the 31 OpenWave rows deferred. It refuses to replace an existing file.

```sh
python -m model.evaluation.scorecard --new law_folder
python -m model.evaluation.scorecard --check
python -m pytest -q model/evaluation
```

For a manually maintained card, edit the status and evidence in each row. Put detailed records below the table or link them. Identify the first missing comparison and its control. A closed row needs the theorem hypotheses established on the actual repair and observer records, including what is delivered after settlement. A replay of a supplied quantum sampler, update, metric or gravitational source is conditional evidence. Each of **Open**, **Conditional** and **Partial** keeps the OpenWave rows **Deferred**. When every OPH requirement including A1–A3 is **Closed** on one construction, change the decision to “Assess all 31 OpenWave readings on this same law.” and open the 31 comparisons. Archived grades apply to their original tests.

The official reference law can use short criterion names in its common section. Its card links to the full requirements and retains every ID in order. **Open**, **Partial** and **Conditional** apply to any row. A proof from the supplied simulator architecture that establishes the complete observer reading earns full local credit on its proved domain. Mark it **Demonstrated** for A1–A3 and OPH-01–20, or **Solved** for OW-01–31. Each non-Open row links to a file of evidence in the repository. Creating the official card with `--new` gives this format. Both `--sync` and `--write` check its contents and preserve its wording.

On expanded cards the checker compares the common wording and order with the requirements. The tests verify local links and line ranges in the common section and check that each named Lean declaration is on the cited line. When editing a paper, check that each linked passage still contains the argument. A reviewer still has to verify that the proof or record discharges each premise. When changing the common table, run `python -m model.evaluation.scorecard --sync` to refresh the wording and source links on expanded cards. The generator adjusts paths for each card’s location. This rewrites the common section and the blank template, preserving the status and evidence columns and sections below the table. Review the meaning of every affected grade. A changed or missing ID needs explicit migration.

## Generated results and earlier evidence

Duet, Rays and Return Vote replay the checklist used for their original assessments.
The [historical extract](requirements_e3639d1446.txt) contains the table and proof-map line
from [the requirements at e3639d1446](https://github.com/FloatingPragma/observer-patch-holography/blob/e3639d14469daeb1801a6cff83923950168ae26f/model/candidate_laws/REQUIREMENTS.md).
Its line references belong to that revision. The extract supplies no grades or evidence.
The same parser and status checks apply to both editions. The current guide continues to
govern live cards. The sync command leaves the archive unchanged.

To verify the extract in a checkout with that revision, compare the selected lines in source order.

```sh
git show e3639d14469daeb1801a6cff83923950168ae26f:model/candidate_laws/REQUIREMENTS.md |
  grep -E '^\||\[OPH proof map\]' | cmp - model/evaluation/requirements_e3639d1446.txt
```

The first command below renders both complete Duet files from the saved
[`EVALUATION.json`](../archived_laws/duet/EVALUATION.json) and checks the other two archived cards.
The second runs [Duet's evaluator](../archived_laws/duet/evaluate_law.py) on the evidence
and compares both generated files with the archive, including [the scorecard](../archived_laws/duet/SCORECARD.md).
The original module name works through the [compatibility path](../candidate_laws/__init__.py).
For the archived [Janus v1](../archived_laws/janus/README.md), `python -m model.archived_laws.janus.replay` settles its stored runs again
and compares them with the records.

```sh
python -m pytest -q model/evaluation/test_scorecard.py
python -m model.candidate_laws.duet.evaluate_law --check
```

**The live checks** (`carrier_checks`, `parameter_check`). The cell has the 12-port, 30-seam incidence of the
icosahedron. Every directed seam write is a complete family of Kraus operators at five contrasts. The booked port
generator is Hermitian, couples only ports that share a seam, commutes with the sixty rotations of the cell, and has a
triplet as its first level above the ground level. One write per gateway covers the spheres of 20, 80 and 320 cells.
Every declared parameter names its provenance and declares no mass, gauge group or space dimension.

**The detailed rows** (`check_row`, `check_source`). Every row names one property that OPH needs, why it needs it, its grade and
its evidence. Demonstrated means a theorem or the records establish the property on the stated domain. Partial identifies a proved or
recorded part and a named open link. Open leaves it undecided. A grade above Open needs evidence in the
repository, and every evidence path, line range and Markdown heading must exist. An OpenWave row carries a `row_review`
with the reading, the limit, the source and the expected mark. Only the OpenWave maintainers award marks.
