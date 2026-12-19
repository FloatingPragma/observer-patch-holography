# Replay the transported clocks

## 1 · Inputs and law identity

The first four L2 bookings use the [complete matching archives](../wall_balance/REPLAY.md).
The two additional panels use the standalone Collider at
[5e1371f8276a9b01989c3dbc855c178da660f31d](https://github.com/muellerberndt/large-defect-collider/tree/5e1371f8276a9b01989c3dbc855c178da660f31d)
and the calibration and generation scripts from
[Mario Poneder's PR 1380 at fb21b5380](https://github.com/FloatingPragma/observer-patch-holography/tree/fb21b5380965afabba1f30f47bc359950f7208a0/model/candidate_laws/unison_spindle/registration).
Use a separate checkout for each pinned revision. The SHA-256 of
`registration/learned.json` is
`d0a48ef63ed2ce49d41f311232a2b9c1ce58aed65ebd75d464e6ebb0d2ea2ff6`.
The four additional manifest hashes are pinned in
[replication.py](replication.py). Their keys run from L2-426093 to
L2-473093 and L2-474093 to L2-521093 at increments of 1,000.

From the root of the pinned PR checkout, set `LDC` to the clean
standalone Collider checkout and `DATA` to a writable absolute
directory with no existing validation or receivers subfolders.
Use the model Python environment and Node. For each law the
generation script executes the entire repair and checks a second
execution against the saved files. It verifies delivery to homes
0 and 319. No external service is required during simulation.

~~~sh
p=model.candidate_laws.unison_spindle.registration
python -B -m "$p.fresh" "$DATA/validation" "$LDC"
python -B -m "$p.fresh" "$DATA/receivers" "$LDC" --receiver
python -B -m "$p.predict" "$DATA/validation"
python -B -m "$p.intervals" "$DATA/validation"
python -B -m "$p.receiver" "$DATA/receivers"
~~~

All 192 replays agreed byte for byte for `home.json`, `pass.npz`
and `versions.npz` and verified both active receipts. Comparing
the last three commands with `predictions.json`, `intervals.json`
and `receiver.json` gave identical counts and classifications
and maximum absolute numerical differences below $5\times10^{-10}$.
This reproduces the two validation panels using the frozen
angles. It does not repeat their original 160-pair training
and message archive.

## 2a and 2b · Read the clock comparisons

From the root of this checkout with the same `DATA`,

~~~sh
p=model.candidate_laws.unison_spindle.wall_clock
python -B -m "$p.timing"
python -B -m "$p.replication" "$DATA" --workers 2
python -B -m "$p.closing" "$DATA" --workers 2
python -B -m "$p.check"
python -B -m "$p.depth" "$DATA" --workers 2
python -B -m pytest -q model/candidate_laws/unison_spindle/wall_clock
~~~

The commands replace their own analysis reports. The external
panels are checked by recomputing the receipts, hashing the
actual data files and rebuilding the complete manifests before
accepting the results. The checked-in reports keep every case.
The independent calculation on the four common gravity histories
uses the other endpoint words, trigonometric chord inversion,
a spectral hand rotation, the accumulated idle time at each
home and an independent field calculation. In the closing frame
it rotates each operation in laboratory time. The [largest
probability discrepancy](check.json) is below $1.1\times10^{-10}$.

[Tests](test_timing.py) read the four local spheres with the
sign inputs separated from the predictor, reject a too-short
slot and a damaged firing mask, compare the integer path counts
with a second route reader, and check every deposited aggregate.
The comparison of clock frames through write 48 uses the full
nonlinear drive. Beyond that prefix only the [geometric bound](DEPTH.md)
is applied, using the actual recorded transfers through settlement.
