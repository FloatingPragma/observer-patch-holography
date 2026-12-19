# Reproducing the receiver comparisons

From the repository root use the pinned Python requirements, including
python-flint, plus [the ordinary Thread material](../clock_past/REPLAY.md).
For a compact replay the committed packets suffice. Numerical scores can
vary in the last digits. The comparison tests include numerical tolerances.

~~~sh
p=model.candidate_laws.unison_thread.signal_clock
d=model/candidate_laws/unison_thread/signal_clock
python -m pytest -q "$d"
for item in axis lineage support feasible corner power
do
    python -m "$p.$item" | cmp - "$d/$item.json"
done
python -m "$p.analytic" | cmp - "$d/nonzero.json"
python -m "$p.detect" | cmp - "$d/scores.json"
python -m "$p.read" | cmp - "$d/arrival.json"
(cd Lean && lake env lean "../$d/Corner.lean")
~~~

## Whole-sphere replay

Use a new scratch directory with space for all the settlements.
The Collider checkout must contain the object at the pinned Git
revision in the [manifest](view/manifest.json). The runner extracts
that file, verifies its hash and uses it on every active write.

~~~sh
w=$(mktemp -d)
ldc=../large-defect-collider
python -m model.candidate_laws.unison_thread.clock_past.fresh.run "$ldc" "$w/base"
python -m "$p.run" "$ldc" "$w/out"
python -m "$p.fresh" "$ldc" "$w/base" "$w/out" "$w/detector"
python -m "$p.reply" "$ldc" "$w/back"
python -m "$p.reply" "$ldc" "$w/back" "$w/base" "$w/return_meter"
python -m "$p.corner_run" "$ldc" "$w/corner"
python -m "$p.reverse_run" "$ldc" "$w/reverse"
python -m "$p.packet" "$w/base" "$w/out" "$w/view"
python -m "$p.return_packet" "$w/base" "$w/out" "$w/back" "$w/return_view"
python -m "$p.corner" "$w/base" "$w/out" "$w/back" "$w/corner" "$w/reverse" "$w/corner_view"
for folder in view return_view detector return_meter corner_view
do
    diff -qr "$w/$folder" "$d/$folder"
done
python -m "$p.lineage" "$w/base" | cmp - "$d/lineage.json"
python -m "$p.support" "$w/base" "$w/out" | cmp - "$d/support.json"
python -m "$p.analytic" "$w/base" "$w/currents.npz"
python -m "$p.feasible" "$w/base" "$w/out" "$w/back" "$w/feasible.npz"
cmp "$w/currents.npz" "$d/currents.npz"
cmp "$w/feasible.npz" "$d/feasible.npz"
~~~

The raw appointments, loop meters and version files for the original,
six settings, two replies and two extension controls stay outside Git.
For the six fresh-meter runs both executions and full delivery checks
occur in memory. The [exporter](fresh.py) preserves full array hashes,
both seals and the detector columns for the independent comparison.
No history is cut short at a readout. All compact inputs are selected
after the actual stop, late replay and delivery checks.

The [first](PLAN.md), [fresh](DETECT.md), [reply](RETURN_PLAN.md),
[extension](CORNER_PLAN.md) and [reverse](REVERSE_PLAN.md) plans
correspond to local commits `9a86cf48b`, `3fc660264`, `a2871d44b`,
`6d6b2c113` and `d02b14301` respectively. The analytic proof, support
bounds, hand tracing, variable lapse examples, paired scores and
approximation control are follow-ups on the stated records.
