# Replay the ten-holder v4 comparison

**HOLD · Partial locally · Expected ⚠️.** [Draft](PR.md) · [Review](REVIEW.md) · [Source list](SOURCE_INPUTS.json)

From the repository root with Python 3.10 or newer run the offline checks.

~~~sh
python3 -I -B openwave/13/v4/verify_manifest.py
python3 -I -B openwave/13/v4/headline.py
python3 -I -B openwave/13/v4/test_headline.py
~~~

These commands use only the standard library. They bind five numerical receipts, check the price margins, a conservative .084 upper bound on low-space overlap for splits, delay and bridge controls, and the two-line sign, charge and endpoint results. They do not compute the 6,300 eigenvectors. The tighter four-line bounds on three signs, charge and split probability require the full calculation below.

## Reproduce the source and detector calculations

On [the RER evidence revision](https://github.com/FloatingPragma/observer-patch-holography/blob/169eb8788f3fa67078beb2b2d773dbc9accb5b66/model/candidate_laws/reciprocal_seam_v4/openwave/row_13/REVIEW.md) with the project environment, run

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model/candidate_laws/reciprocal_seam_v4/openwave
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$p/row_13/test_steady_pair.py" "$p/row_13/test_steady_floor.py" "$p/row_13/test_steady_end.py" "$p/row_13/test_steady_bridge.py" "$p/row_13/test_low_four.py" "$p/row_14/test_steady_charge.py"
lean +leanprover/lean4:v4.29.1 "$p/row_13/SteadyFloor.lean"
~~~

The full test generates the signed operator bases, checks direct motion, tests the independent and joined comparisons and verifies the four-line observables. All predictions use simulated releases on archived wiring. No new settlement or network access is part of the measurement.
