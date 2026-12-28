# Reproducing the results

From a clean clone, with Python 3.12 (3.11 runs the model alone):

```sh
python3 -m venv .venv && . .venv/bin/activate
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
```

On Windows, use `git clone -c core.longpaths=true` with the repository URL.
Some records under `model/archived_laws` exceed the traditional 260-character path limit.

## The model

```sh
python -m model                                                # settle the four stored runs again and compare every book, clock and seal
python -m model run janus --level 0 --seed 321 --observer 6    # one observer's records as JSON
python -m pytest -q model/candidate_laws/janus                 # the tests of the earlier reference law
python -m model cosmology                                      # the values that follow from 202 splits
```

The runs of the repair law that the papers cite are public with their checksums at
[floatingpragma.ai/experiments](https://floatingpragma.ai/experiments/), and the
[executable-model paper](paper/executable_observer_construction.pdf) names each one. The runnable
model in this repository replays the earlier reference law. Its stored runs cover screens of 20
and 80 cells with seeds 321 and 881.
`python -m model` settles these four runs again by the law's own repair, in three orders of
ready work, and compares every book, clock and seal with the
[stored records](model/candidate_laws/janus/records/results.json). The law uses signs and integers
only, so the comparison is exact on every platform. The second command exports the records of
registered cell 6 at level 0, which is screen home 2. The [law's page](model/candidate_laws/janus/README.md)
explains the rule and gives one command for each of its readings, and its
[scorecard](model/candidate_laws/janus/SCORECARD.md) says which theorem premises those readings
discharge.

## The calculations behind the papers

```sh
SYMPY_GROUND_TYPES=python python -m pytest -q -n 4 --dist loadfile code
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
