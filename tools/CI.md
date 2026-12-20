# Continuous integration

Two workflows. Each finishes in well under 30 minutes.

- **`.github/workflows/ci.yml`** runs on every push to `main`, pull request and release tag.
  - `checks`: prose style, links, the custody of the frozen predictions, and the tests of the tools.
  - `law`: the tests of the model: a fresh settlement of the eight stored runs of the Unison Spindle law, the reference
    law, and the tests of the laws under investigation. Two jobs share the suite. The listed Thread and Spindle
    replay directories run on Apple silicon. The remaining directories run on Ubuntu. Both jobs must pass.
  - `papers`: builds every paper and the book and requires the committed PDFs to match.
- **`.github/workflows/lean.yml`** runs when a proof changes. It rejects admissions, axioms and compiled evaluation, builds
  the whole library and checks the proofs kept beside the experiments, one Lean process per core.

Run the same checks before a push:

```sh
python -m pip install -r requirements.txt
python tools/check_reader_style.py && python tools/check_links.py && python tools/check_custody.py
python -B -m pytest -q -W error -o consider_namespace_packages=true model tools paper/tools
python tools/refresh_paper_release.py --preview && python tools/build_book_pdf.py
python tools/check_lean_library.py && (cd Lean && lake exe cache get && lake build)
```

`python -m model` settles the eight stored runs of the Unison Spindle law (Levels 1 and 2) again by the law's own
repair, through delivery and every seal, and compares them with the stored records. The integer history in `home.json`
is the same on macOS and Linux for these runs and is compared byte for byte, with the integer receipts of home 0 and
the last home. The
floating-point arrays in `pass.npz` and `versions.npz` depend on the linear algebra library: Accelerate on macOS and
OpenBLAS on Linux round differently. They are compared only with `--arrays` or where a stored run names the running
platform, and the stored runs name none. CI therefore checks `home.json` and the integer receipts of all eight runs and
no array bytes. `python -m model --full` adds the eight fresh Level 2 runs of the confirmation cohort.

A test belongs in the folder of what it tests, named `test_*.py`. Keep it under a minute. A test that needs the Large
Defect Collider beside this repository carries `@pytest.mark.collider` and is skipped where the Collider is absent. A
receipt written on another machine may differ by floating-point rounding: `model/conftest.py` says what counts as rounding.
