# Reproduce the regular-ball comparison

Use the repository Python model environment, Node, and a
[Collider checkout](https://github.com/muellerberndt/large-defect-collider)
containing `1510d6f5e11f963990f80451bf813f30eab4ccac`.
The [generator](generate.py) uses its load kernel at
`docs/arc/kernel/sphere.js`, SHA-256
`58d981a28455cb991acc2d999dd9b5616986d671506c8997127ec7b98f4688a2`.
Spindle performs the hand, meter and journal operations on the
active run. Independently repeat with Python, require identical
records and audit versions, final loads and arrivals. The
[earlier twenty archives](../wall_balance/REPLAY.md) retain
their original receipts.

From the repository root use a new output directory.

~~~sh
mod=model.candidate_laws.unison_spindle.regular_ball
python -m "$mod.generate" ../large-defect-collider /tmp/spindle-regular-check
~~~

Compare the [new run manifest](sample/manifest.json) with
`7acbfc8cd7d9f23f029f1b62b16a40ad3b5ce2ba9ec8ccf1173a421320dcc657`
and [arrivals](sample/arrivals.json) with
`dd5c4382067795a2fde02ccbf592450cee8d048e57792ac8d3c98f0ae160e224`.
The run manifest gives both local receipt hashes and the file
hashes for every sphere. The active payload agrees at the two
receivers. Their own final signs and seals can differ. Each
stored version file is a raw output of the original repair.
Only delivered records enter the decoder.

To calculate with the archived histories, run these in order.
They replace only the derived JSON reports beside the programs.

~~~sh
mod=model.candidate_laws.unison_spindle.regular_ball
python -m "$mod.measure"
python -m "$mod.station"
python -m "$mod.independent"
python -m "$mod.hidden"
python -m pytest -q model/candidate_laws/unison_spindle/regular_ball
(cd Lean && lake env lean ../model/candidate_laws/unison_spindle/regular_ball/Interior.lean)
~~~

Replays of the nonlinear connection over many steps can diverge
numerically with different libraries. Keep the actual receipts
fixed when testing the decoder. The independent electric-only
calculation uses no such replay. In `stations.json` each
`resolved` hex string packs one bit per home from 0 through 319,
most significant bit first. Each triple for an individual
comparison gives first label, second label and the lower bound
on the signed change. Positive bounds resolve that direction.

## Energy and flight times

For the 40 local histories use the archives above and both L2
[clock panels](../causal_clock/records.py) with the [manifest
hashes](loop.json). Generate the external histories with
[the standalone clock instructions](../wall_clock/REPLAY.md).
Use the same absolute `DATA` path. Neither the clock calibration
nor any measured hand sign chooses an electric cut.

~~~sh
mod=model.candidate_laws.unison_spindle.regular_ball
python -m "$mod.work"
python -m "$mod.loop"
python -m "$mod.floor"
python -m "$mod.validation" "$DATA" --workers 3
python -m "$mod.audit_work" "$DATA"
python -m "$mod.transit" "$DATA"
python -m "$mod.history" "$DATA" --workers 3
(cd Lean && lake env lean ../model/candidate_laws/unison_spindle/regular_ball/Work.lean)
~~~

The external panels are validated against both deliveries
and the pinned manifests. The 136 histories give 3,213
early paired cuts. `audit_work.json` reports discrepancies
with the independent calculation. The tests use the archived
data to check the source selection, covariance and transit cycles.

## One receiver on a fresh selection

Use the pinned standalone Collider checkout above as `LDC`
and a separate nonexistent directory as `RUN`. The first
command runs every repair to its native stop, verifies a replay
with the same law, checks both deliveries and writes the manifest
and the settings-only selection. The second checks the retained
record in this repository. It does not select a sphere.

~~~sh
mod=model.candidate_laws.unison_spindle.regular_ball
python -m "$mod.prospective" "$LDC" "$RUN"
python -m "$mod.receiver"
~~~

Compare `$RUN/manifest.json` byte for byte with
[the 32 bookings](receiver/manifest.json). Compare the selected
key and predicted scores against [the frozen choice](receiver/selection.json),
allowing for floating point roundoff. The manifest includes
hashes of all three files and both receipts for every sphere.
The complete selected journal is retained. The generator
reproduces the remaining archives locally.

## Optical comparison

Use the same `DATA` path as for the energy test. The optical
reader uses the selected journal and all 136 earlier histories.
The other 31 bookings enter only the preparation choice.

~~~sh
mod=model.candidate_laws.unison_spindle.regular_ball
python -m "$mod.optics" "$DATA"
python -m pytest -q model/candidate_laws/unison_spindle/regular_ball
(cd Lean && lake env lean ../model/candidate_laws/unison_spindle/regular_ball/Optics.lean)
~~~
