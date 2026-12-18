# Reproducing the results

From a clean clone, with Python 3.12 (3.11 runs the model alone):

```sh
python3 -m venv .venv && . .venv/bin/activate
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
```

## The model

```sh
# the reference law: its tests, then a fresh settlement of a sphere of 1,280 homes
python -m pytest -q model/candidate_laws/unison
python -B -m model.candidate_laws.unison.round_screen.spectra.campaign 3 1804 /tmp/arc-repeat
python -m model cosmology                                           # the values that follow from 202 splits
python -m pytest -q -n auto --dist loadfile model                   # every test of the laws and their readings
```

The [Unison Arc law](model/candidate_laws/unison/round_screen/README.md) is the reference law of
the model, and other laws are under investigation. The final law, the one that unifies the theory
and discharges all premises, has not been found. The search for that law is work in progress. The
law's page explains it, and each folder of readings holds its counts, the program that produced
them and a test. The published runs settle twenty complete spheres of 20 to 5,120 homes.
[How to download and check them](docs/research/LSS202_DATA.md).

## The calculations behind the papers

```sh
python -m pytest -q code
```

The [code guide](code/README.md) gives one command per result.

## The proofs

```sh
cd Lean
lake exe cache get
lake build
```

The closing table of each paper links its machine-checked statements. Proofs that belong to a
reading of the law lie beside it. `python tools/check_experiment_lean.py` checks them, and
`python tools/check_lean_library.py` confirms that the library contains no gaps and no axioms of
its own.

## The papers and the book

```sh
python tools/refresh_paper_release.py --preview
python tools/build_book_pdf.py
```

The builds need Tectonic 0.15.0, Pandoc 3.8.3 and `pdftotext`. They are deterministic: a rebuild
returns the committed bytes.

## The frozen predictions

```sh
python tools/check_custody.py
```

This confirms that no file has changed since it was stamped and that every timestamp leads to
its Bitcoin block.

GitHub runs the same checks on every push. [What runs where](tools/CI.md)
