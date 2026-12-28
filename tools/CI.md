# Continuous integration

The model job allows 40 minutes. CI skips the archived laws, their experiments and the Janus Balance replays.

- **`.github/workflows/ci.yml`** runs on every push to `main`, pull request and release tag.
  - `checks`: prose style, links, the custody of the frozen predictions, and the tests of the tools.
  - `law` runs the repair law and model tests on one runner with four pytest workers.
  - `calculations` runs every test under `code/` with the pinned Python dependencies. The job allows 90 minutes.
    Each worker runs complete test files so calculations can reuse their module fixtures.
  - `papers`: builds every paper and the book and requires the committed PDFs to match.
- **`.github/workflows/lean.yml`** runs when a proof changes. It rejects admissions, axioms and compiled evaluation, builds
  the whole library and checks the proofs kept beside the experiments, one Lean process per core. The experiment
  proof check allows 35 minutes within the 65-minute job budget.

Run the same checks before a push.

```sh
python -m pip install -r requirements.txt
python tools/check_reader_style.py && python tools/check_links.py && python tools/check_custody.py
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 SYMPY_GROUND_TYPES=python
python -B -m pytest -q -n 4 --dist loadfile code
python -B -m pytest -q -W error -n 4 --dist loadfile --durations=12 -o consider_namespace_packages=true --ignore=model/archived_laws --ignore=model/experiments --ignore=model/candidate_laws/janus_balance model
python -m pytest -q tools paper/tools
python tools/refresh_paper_release.py --preview && python tools/build_book_pdf.py
python tools/check_lean_library.py && (cd Lean && lake exe cache get && lake build)
```

To replay Janus Balance locally, run this optional check from the repository root.

```sh
python -B -m pytest -q -W error -n 4 --dist loadfile -o consider_namespace_packages=true model/candidate_laws/janus_balance
```

`python -m model` settles the four stored runs of the [repair law](../model/candidate_laws/janus/README.md) (20 and
80 cells, seeds 321 and 881) again by the law's own repair, in three orders of ready work, and compares every book,
clock and seal with the [stored records](../model/candidate_laws/janus/records/results.json). The law uses signs and
integers only, so the comparison is exact on every platform.

## Adding tests

A test belongs in the folder of what it tests, named `test_*.py`. Keep it under a minute. A test that needs the Large
Defect Collider beside this repository carries `@pytest.mark.collider` and is skipped where the Collider is absent. A
receipt written on another machine may differ by floating-point rounding: `model/conftest.py` says what counts as rounding.
