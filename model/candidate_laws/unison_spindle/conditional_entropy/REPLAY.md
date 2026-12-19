# Repeat the entropy and area comparisons

## 1 · Settlements

The [standalone Collider](https://github.com/muellerberndt/large-defect-collider/tree/5e1371f8276a9b01989c3dbc855c178da660f31d)
ran all eight new random L2 bookings with each law and verified
a second execution byte for byte. [All delivered records](sample)
are included. Each sphere starts with 320 homes, load weights
1 to 5 to 1 on 0, 1 and 2, a random appointment order from the
ballots, reset hands and zero electric signal. Each runs until
the law's own stop and delivers to the seals. The two laws have
1,083 active writes each. The [receiver audit](../clock_trial.py)
checks file digests, agreement of homes 0 and 319, the absence of
a seed in their unpacked reports, matching receipts and settlement.
The active labels use the [reference calibration](../diamond/FIELD.md).
Receipt and seal dates use each receiver's own writes.

| Law | Manifest SHA-256 |
|---|---|
| [Spindle](spindle.json) | `60387bd7af392ac3c32bea115c64988114cf914d4c637d4ad2f3a92346c12aee` |
| [Loom](loom.json) | `3de4eebd090d6c3c39baa1baf9760f0ef901645328cc2b6137ad4e8d248b0361` |

The [separate NumPy executions](replay.py) agree on the
transactions, every active sign and all four unpacked analogue
columns on all 16 runs in this environment. See [all maxima](replay.json).
The two laws on matching bookings share settlements and analogue
reports. Their hand signs can differ. The replays add no samples.

## 2a and 2b · Reproduction

Use the repository model Python environment with `python-flint`,
NumPy, SciPy and pytest. From the repository root, set `LDC` to
a clean checkout at the linked commit. To use the included
records, skip the two lines inside the optional block. Set
`DATA` and `RUN` according to the [earlier replay](../diamond/README.md#replay).
They point to the two 48-booking comparisons in Mario Poneder's
[clock calibration](https://github.com/FloatingPragma/observer-patch-holography/pull/1380)
and the extra 32 Spindle bookings. The earlier 28 and 12 use their
original manifest pins. The history L2-788093 enters once.

~~~sh
m=model.candidate_laws.unison_spindle.conditional_entropy
p=model/candidate_laws/unison_spindle/conditional_entropy
base="$p/sample"
# Optional full rerun with Node, in an empty directory
base=$(mktemp -d)
python -m "$m.generate" "$LDC" "$base"
# End optional block
python -m "$m.matched" "$base"
python -m "$m.replay" "$base"
python -m "$m.interval" "$base/spindle"
python -m "$m.selector" "$base/spindle"
python -m "$m.archive" "$DATA" "$RUN"
python -m "$m.surface" "$DATA" "$RUN" "$base/spindle"
python -m "$m.price"
python -m "$m.receiver"
python -m "$m.incidence" "$DATA" "$RUN" "$base"
python -m pytest -q "$p"
(cd Lean && lake env lean "../$p/Stock.lean")
~~~

Commands replace the derived reports. The single-history second
calculation and tests use the included deliveries. The two tests
of entropy resolution calculate response probabilities from
settings. The stock comparison uses the actual opening, closing
and loop measurements. Alternate transfer assignments in the
formulas and tests are algebra checks. No alternate outcome
file supplies measurements. The confidence statements concern
the specified independent instrument in each comparison family.
The plans document the sequence of exploratory and prospective
choices and were committed with the results.
