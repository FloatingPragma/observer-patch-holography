# Reproduce the comparisons

Run from the repository root with the Python model test environment
including NumPy, SciPy, SymPy, python-flint and pytest. The generation
step also needs Node and a local [Collider checkout](https://github.com/muellerberndt/large-defect-collider)
with the kernel commit available. The analysis can use the archived
settlements directly.

## 1 · Preparation and receipts

The [generator](generate.py) takes the first four nontrivial
neutral L2 openings starting at 741093. It extracts
`docs/arc/kernel/sphere.js` at
`1510d6f5e11f963990f80451bf813f30eab4ccac`
and checks its SHA-256
`58d981a28455cb991acc2d999dd9b5616986d671506c8997127ec7b98f4688a2`.
It calls the [native forward path](../trial_booking.py), checks
both orders and the final loads, audits the versions and compares
the complete history and arrays with the independent Python
execution. The two hands have separate version files. The common
electric channel counts once.

```sh
mod=model.candidate_laws.unison_spindle.wall_balance
python -m "$mod.generate" ../large-defect-collider /tmp/spindle-new-settlements
```

Choose a new output path. Compare the generated manifests with
the following SHA-256 values before using the archive. Individual
file digests and receiver comparisons live in the manifests.

| Manifest | SHA-256 |
|---|---|
| [Fresh Spindle](fresh/spindle/manifest.json) | `d8e4e47415ddb7027f316b901c6c3793da80dee05be96cf9b97e47ffe25c14a1` |
| [Fresh Loom](fresh/loom/manifest.json) | `4c55fa997e261e58d8292a86bb419410ae24ace64e9db4fa3e357d69efffe49a` |
| [Neutral Spindle](../dipole_clock/neutral/manifest.json) | `6260b5654c46b1b8a000a73e067b4a7a0816c572796a6f81653bb583193f63ea` |
| [Unconditioned Spindle](../dipole_clock/check/manifest.json) | `19ed888a71445490fbfa99322134977c1485b6865fccc842b15c760e3f41f951` |

The [extra meter comparison](meter.json) also records four pins
for the [archived clock controls](../causal_clock/records.py).
They enter that comparison alone.

## 2a and 2b · Recalculate

These commands overwrite the analysis reports beside the programs.
They leave the archived input files alone. Floating point reductions
can vary slightly by library. Compare numerical outputs within the
tolerances in the tests. The [delivery audit](arrivals.py) checks
the local seals separately from the shared active words. The
[power test](power.py), [station bounds](areas.py) and
[independent check](independent.py) read only received data for
their estimates. The analytic interpolation, the cut examples,
the alternative accelerations and the trajectory checks use
the full public conditional drive. They are separate from the
tests that use only the two meters and layout.

```sh
mod=model.candidate_laws.unison_spindle.wall_balance
for step in power arrivals angular examples smooth stations history order meter areas acceleration boosts independent
do
    python -m "$mod.$step" || exit 1
done
python -m pytest -q model/candidate_laws/unison_spindle/wall_balance
cd Lean
lake env lean ../model/candidate_laws/unison_spindle/wall_balance/Balance.lean
```

[Balance.lean](Balance.lean) checks finite algebraic implications.
The angular integrals have a separate [symbolic calculation](angular.py).
The [analytic existence argument](COLLAR.md) and the link between
physical instruments and the proposed geometry are outside the
Lean checks. No recorded area, absolute length, clock gain or
gravitational coupling is supplied by those checks.
