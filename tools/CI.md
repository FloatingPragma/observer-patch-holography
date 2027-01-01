# Continuous integration

Level-indexed repair, the OPH reference repair law, is the only law under test. The tests and proofs of earlier laws
and the tests of calculations that no current paper cites stay in the tree and run locally.

- **`.github/workflows/ci.yml`** runs on every push to `main`, pull request and release tag.
  - `checks`: prose style, links, the custody of the frozen predictions, and the tests of the tools.
  - `law` runs the tests of level-indexed repair, its evaluation checks, the scorecard tools and the law-independent model tests
    on one runner with four pytest workers. The job allows 40 minutes.
  - `calculations` runs the tests of the calculations that a current paper cites with `\coderef`, as
    `tools/paper_calculation_tests.py` lists them, with the pinned Python dependencies. The job allows 45 minutes.
    Each worker runs complete test files so calculations can reuse their module fixtures.
  - `papers`: builds every paper and the book and requires the committed PDFs to match.
- **`.github/workflows/lean.yml`** runs when a proof of the library, of level-indexed repair or of a calculation under
  `code/` changes. It rejects admissions, axioms and compiled evaluation, builds the whole library and checks the
  proofs kept beside the experiments of level-indexed repair and the calculations, one Lean process per core. The
  proofs beside archived laws and earlier experiments stay in the tree and are not checked. The experiment proof check
  allows 35 minutes within the 65-minute job budget.

Run the same checks before a push.

```sh
python -m pip install -r requirements.txt
python tools/check_reader_style.py && python tools/check_links.py && python tools/check_custody.py
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 SYMPY_GROUND_TYPES=python
python -B -m pytest -q -n 4 --dist loadfile $(python tools/paper_calculation_tests.py)
python -B -m pytest -q -W error -n 4 --dist loadfile --durations=12 -o consider_namespace_packages=true model/candidate_laws/level_indexed_repair model/evaluation/level_indexed model/evaluation/test_evaluation.py model/evaluation/test_scorecard.py model/evaluation/test_angular_aperture.py model/test_cosmology.py model/test_conftest_rules.py
python -m pytest -q tools paper/tools
python tools/refresh_paper_release.py --preview && python tools/build_book_pdf.py
python tools/check_lean_library.py && (cd Lean && lake exe cache get && lake build)
```

`python -m model.candidate_laws.level_indexed_repair --level 0` settles the smallest sphere under the
[repair law](../model/candidate_laws/level_indexed_repair/README.md), and
`python -B -m model.candidate_laws.level_indexed_repair.verify` replays two released runs buffer by buffer.
To run the tests of an earlier law, or every calculation under `code/`, name the folder:

```sh
python -B -m pytest -q -W error -n 4 --dist loadfile -o consider_namespace_packages=true model/archived_laws/janus
python -B -m pytest -q -n 4 --dist loadfile code
```

## Adding tests

A test belongs in the folder of what it tests, named `test_*.py`. Keep it under a minute. A test that needs the Large
Defect Collider beside this repository carries `@pytest.mark.collider` and is skipped where the Collider is absent. A
receipt written on another machine may differ by floating-point rounding: `model/conftest.py` says what counts as rounding.
