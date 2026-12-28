# Reproducing the results

From a clean clone, with Python 3.12 (3.11 runs the model alone) and a C compiler available as `cc`:

```sh
python3 -m venv .venv && . .venv/bin/activate
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
```

On Windows, use `git clone -c core.longpaths=true` with the repository URL.
Some records under `model/archived_laws` exceed the traditional 260-character path limit.

## The model

```sh
python -m model.candidate_laws.level_indexed_repair --level 0                                # settle the smallest sphere under the repair law
python -m model.candidate_laws.level_indexed_repair --level 0 --placement 12 --journal Ada   # Ada's book as JSON lines
python -m model                                                                              # replay the Level 0 and Level 1 records
python -m pytest -q model/candidate_laws/level_indexed_repair                                # the tests of the repair law
python -m model janus                                                                        # replay the four earlier Janus runs
python -m model cosmology                                                                    # the values that follow from 202 splits
```

The runs of the repair law that the papers cite are public with their checksums at
[floatingpragma.ai/experiments](https://floatingpragma.ai/experiments/) as release `20261227-lir-v1`,
and the [executable-model paper](paper/executable_observer_construction.pdf) names each one. The
first command settles the sphere of 20 homes: 3,184 payments, 114 units collected, and the credits
that Ada and Bea receive. Run the second with `--journal Bea` to compare the other book. The third
regenerates the Level 0 and Level 1 runs of the release and requires every native buffer to equal
the [stored fixtures](model/candidate_laws/level_indexed_repair/fixtures/README.md) and the payloads
on both sides of every working contact to match. The
[law's page](model/candidate_laws/level_indexed_repair/README.md) explains the rule and how to settle
larger spheres and the region of the level 202 sphere, and its
[scorecard](model/candidate_laws/level_indexed_repair/SCORECARD.md) says which theorem premises those
readings discharge. Use `python -m model --all` to check all eleven ordinary release histories.

`python -m model janus` settles the four stored runs of the
[earlier reference law](model/candidate_laws/janus/README.md) again, in three orders of ready work,
and compares every book, clock and seal with its
[stored records](model/candidate_laws/janus/records/results.json).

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
