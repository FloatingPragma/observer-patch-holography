# Continuous integration

The model job allows 65 minutes for the full suite, including the complete archive replays.

- **`.github/workflows/ci.yml`** runs on every push to `main`, pull request and release tag.
  - `checks`: prose style, links, the custody of the frozen predictions, and the tests of the tools.
  - `law`: the tests of the model: a fresh settlement of the eight stored runs of the Unison Spindle law, the reference
    law, and the tests of the laws under investigation.
  - `calculations` runs every test under `code/` with the pinned Python dependencies. The job allows 90 minutes.
    Each worker runs complete test files so calculations can reuse their module fixtures.
  - `papers`: builds every paper and the book and requires the committed PDFs to match.
- **`.github/workflows/lean.yml`** runs when a proof changes. It rejects admissions, axioms and compiled evaluation, builds
  the whole library and checks the proofs kept beside the experiments, one Lean process per core. The experiment
  proof check allows 35 minutes within the 65-minute job budget.

Prepare the [archive arithmetic](#replaying-the-original-numerical-operations)
before running the model tests. Run the same checks before a push.

```sh
python -m pip install -r requirements.txt
export OPH_REPLAY_KERNEL="$PWD/temp/replay-collider/docs/kernel"
python tools/check_reader_style.py && python tools/check_links.py && python tools/check_custody.py
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 SYMPY_GROUND_TYPES=python
python -B -m pytest -q -n 4 --dist loadfile code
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

## Replaying the original numerical operations

Before the model tests, prepare a separate checkout with Node 22.14 or later available.

```sh
git clone --filter=blob:none --no-checkout https://github.com/muellerberndt/large-defect-collider.git temp/replay-collider
git -C temp/replay-collider sparse-checkout set docs/kernel
git -C temp/replay-collider checkout --detach 5e1371f8276a9b01989c3dbc855c178da660f31d
export OPH_REPLAY_KERNEL="$PWD/temp/replay-collider/docs/kernel"
```

The [archive arithmetic fixture](../model/candidate_laws/conftest.py) runs only where
the test module requests it. It verifies the [kernel digest](../model/candidate_laws/unison_loom/archive_math.py)
before starting Node. The Collider supplies the operation order of the original NumPy and
Accelerate build for port rotations, loop products and seam updates. In ordinary
[Shuttle and Thread replays](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_shuttle/archive_draws.py),
NumPy and the Collider also draw the same normal errors from the same PCG64 state.
The final state must agree exactly. Only the logarithm in the normal tail can change
the accepted value. The replay rejects differences outside the tail or larger than
two units in the last place. It uses the original arithmetic for the entire draw,
without consulting any receipt. The controlled openings keep their own samplers.
Python runs the repair, records the outcomes and verifies the deliveries. With the variable unset
the same tests run with native NumPy. Different rounding can change later appointments,
the number of repairs and the seals. A native run with a different seal is a separate
history. Keep the original digests for comparison.

The native Relay, Knot, Clasp and Latch receipts also pin the Loom source
files. The [receipt source identity check](../model/candidate_laws/unison_spindle/trial_booking.py)
recognizes the original native identities of `connection.py` and `law.py`
for their exact reviewed revisions after the portable replay adapter and
optional control inputs were added. The original and reviewed native
implementations return identical complete settlements for Level 0 seeds
1990001 and 202612220 and Level 1 seed 6092. All other revisions and files
use their actual SHA-256. The stored receipts
retain their original source identities and their complete content hashes.

The [Latch replay fixture](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_latch/conftest.py)
also selects the original arithmetic for complete settlements with ordinary
and controlled draw streams. The [paired threshold replay](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_latch/light/reciprocal/conftest.py)
checks the independently calculated detector rays against their recorded
values within rounding tolerance and uses the exact recorded preparation
to reproduce the full receipt. Numeric reports compare floating-point
values within stated tolerances and keep the discrete comparisons exact.

## Adding tests

A test belongs in the folder of what it tests, named `test_*.py`. Keep it under a minute. A test that needs the Large
Defect Collider beside this repository carries `@pytest.mark.collider` and is skipped where the Collider is absent. A
receipt written on another machine may differ by floating-point rounding: `model/conftest.py` says what counts as rounding.
