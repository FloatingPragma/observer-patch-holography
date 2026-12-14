# Continuous integration

The repository runs three workflows. Push CI stays short: it checks consistency and runs the tests. Long
replays run nightly.

* `.github/workflows/ci.yml` runs on pushes to `main`, pull requests and release tags, in about 15 minutes.
  Every push to `main` gets a complete run, since GitHub shows a cancelled run as a failing commit and badge. A
  newer push to a pull request cancels its older run.
  * `checks` validates the claim and observable registers, the claim views, axiom consistency, reader
    prose style, receipt paths and the Lean trust inventory, and tests the register and CI tools.
  * `model` runs the model test suite in seven parallel parts. The three `reciprocal_seam` jobs and
    both `reciprocal_seam_v4` jobs check out the public Large Defect Collider beside this repository
    at the revision pinned in `ci.yml`. For v4 one job covers OpenWave rows 1–19 and the other
    covers all remaining tests of that law.
  * `papers` rebuilds every review PDF and the book and requires the committed PDFs to match.
* `.github/workflows/lean.yml` runs the change-aware Lean build when `Lean/**` or a Lean-facing tool changes.
  `tools/check_lean_ci_budget.py` keeps every job under 30 minutes. A pull request saves its Lake build
  cache only when a build ran out of budget, so one busy pull request cannot evict main's cache.
* `.github/workflows/nightly.yml` runs the full Lean build, the mandatory suite (`tools/run_mandatory_suite.py`) and
  every lane of `tools/ci_lanes.py`: the certificate replays, the matched Einstein suites, the candidate laws with
  their evaluation and the model experiments. A failed scheduled run opens or updates one issue labelled
  `nightly-failure`. Dispatch it on a branch with `gh workflow run nightly.yml --ref <branch>`. Dispatches also
  compare the latest public release assets with their tagged commit.

The exhaustive certificate suites run on demand: `python tools/run_mandatory_suite.py --certificates-only`.

Run the model tests as CI does:

    python -B -m pytest -q -W error -o consider_namespace_packages=true model

The option imports every test module under its full dotted name, so two `test_balance.py` files in different
folders do not collide. `model/conftest.py` handles two kinds of local test:

* A test written as a script that imports a neighbour by bare name (`import check`) is imported again with its own
  folder on `sys.path`.
* A test that needs the Large Defect Collider checkout beside this repository or an external data drive is reported
  as skipped where that resource is absent: when it fails because one of its files, modules or
  scripts is missing, or before it runs if it is marked `@pytest.mark.collider`.
* A receipt written on an author's machine and compared exactly (`assert a == b`, `assertEqual` or
  `receipts.matches`) that differs on the runner only by floating-point rounding is reported as an expected
  failure. Rounding means every number agrees to 1e-9, relative or absolute, or to one unit in the last place of a
  value rounded to five or more decimals, and every other value agrees exactly. `model/test_conftest_rules.py`
  fixes what counts as rounding.

The checks job logs each register and candidate grade change with its ID and old and new status. It uses the pull request's base SHA or the previous commit on a push to `main`. After regenerating candidate assessments with `python -m model evaluate --write`, run `python tools/report_grade_changes.py --base HEAD` to compare your working tree with the local commit. A different commit, tag or branch can be supplied. Register rows, executable checks, full criterion grades, candidate premises and joint requirements are tracked separately. Added and removed grades appear with `[absent]` on the corresponding side. Editing evidence or wording alone leaves the grade report empty. The existing target validator independently checks upgrades against the earlier statement.

## Adding a check

A fast consistency check (seconds) goes into the `checks` job of `ci.yml`. A replay goes into `tools/ci_lanes.py`
as a lane with its commands, environment, install profile and measured minutes; it runs nightly.
`tools/test_ci_lanes.py` checks that every lane runs exactly once and that the paths it names exist. Experiment
replays are covered by the tests in their own folder: do not add per-experiment steps to the workflows.

## Custody pins

Receipts bind the code that produces or verifies a result and the data it reads. `code/pin_scope.py` (loaded
from tools/ and model/ through `tools/pin_scope.py`) defines what a pin may bind: prose, papers, documentation,
READMEs, workflow files, Git attribute files and test modules are never pinned. Verifiers that use it drop such
entries from recorded pin maps before comparing, so editing prose does not require renewing their receipts.
