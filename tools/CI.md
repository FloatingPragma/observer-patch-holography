# Continuous integration

Two workflows. Each finishes in well under 30 minutes.

- **`.github/workflows/ci.yml`** runs on every push to `main`, pull request and release tag.
  - `checks`: the observables register, the scorecard, prose style, links, the custody of the frozen predictions, and the
    tests of the tools.
  - `law`: the tests of the reciprocal seam law and of the calculations behind the papers.
  - `papers`: builds every paper and the book and requires the committed PDFs to match.
- **`.github/workflows/lean.yml`** runs when a proof changes. It rejects admissions, axioms and compiled evaluation, builds
  the whole library, and checks the proofs kept beside the experiments.

Run the same checks before a push:

```sh
python -m pip install -r requirements.txt
python tools/check_observables.py && python -m model evaluate --check
python tools/check_reader_style.py && python tools/check_links.py && python tools/check_custody.py
python -B -m pytest -q -W error -o consider_namespace_packages=true model code tools paper/tools
python tools/refresh_paper_release.py --preview && python tools/build_book_pdf.py
python tools/check_lean_library.py && (cd Lean && lake exe cache get && lake build)
```

A test belongs in the folder of what it tests, named `test_*.py`. Keep it under a minute. A test that needs the Large
Defect Collider beside this repository carries `@pytest.mark.collider` and is skipped where the Collider is absent. A
receipt written on another machine may differ by floating-point rounding: `model/conftest.py` says what counts as rounding.
