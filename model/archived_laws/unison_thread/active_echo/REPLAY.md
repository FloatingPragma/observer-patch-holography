# Checking the timed replies

Use the [Thread environment](../REPLAY.md) with the pinned versions,
Node and a sibling Collider checkout. From the repository root the
following commands use the committed receipts.

~~~sh
set -e
p=model.candidate_laws.unison_thread.active_echo
d=model/candidate_laws/unison_thread/active_echo
python -m pytest -q "$d"
python -m "$p.read" | cmp - "$d/results.json"
python -m "$p.guard" | cmp - "$d/guard.json"
python -m "$p.calibrate" | cmp - "$d/calibration.json"
python -m "$p.source" | cmp - "$d/source.json"
python -m "$p.baseline" | cmp - "$d/baseline.json"
~~~

The [first six](view/manifest.json), [two guarded](guard_view/manifest.json)
and [576 source trials](source_view/manifest.json) retain all active
comparison words, appointment orders, active signs, outcome bits,
switch masks and endpoint readings. The [source windows](source_view/recordings.zip)
also include early loop and closing reports. Each manifest binds
the settings, plans, kernel, file digests, complete calculation
digests and receiver seals. Compact files omit some meter and
delivery columns. The following commands regenerate them from the
openings and verify every active repair, the final deliveries and
late legal reexecution before saving the retained measurements.
Use fresh paths.

~~~sh
w=$(mktemp -d)
ldc=../large-defect-collider
python -m "$p.run" "$ldc" "$w/view"
python -m "$p.guard" "$ldc" "$w/guard_view"
python -m "$p.source_run" "$ldc" "$w/source" "$w/source_view"
for v in view guard_view source_view
do
    diff -qr "$w/$v" "$d/$v"
done
~~~

For a further complete replay of the eight coded and prompt histories
use the [independent reader](test_echo.py). It rebuilds the opening,
uses the ordinary alternative-order service with the frozen offer
swaps and the Thread hand rule, then verifies full digests and
deliveries. The [guard tests](test_guard.py) audit both endpoint
policies, including idle gates. The [clock tests](test_calibrate.py)
fit a separate linear program and verify exact supporting inequalities.
The [source tests](test_source.py) recheck all three calibrations
and times from the observed movements.

~~~sh
python -m "$p.test_echo" 1771001 1771002 1771003 1771004 1771005 1771006 1781001 1781002
~~~

Byte comparisons target the generation environment. A replay with
a frozen mask checks fidelity given those settings. The local
decision and switch checks separately test how they were chosen.
