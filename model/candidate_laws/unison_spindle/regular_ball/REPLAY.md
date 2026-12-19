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
