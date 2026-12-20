# Reproduce the native contact and memory checks

Use the [Thread environment](../REPLAY.md) from the repository root.
The full executables also require Node and the [pinned sibling Collider
kernel](../caps/repeat.py). The paired replay uses the same NumPy
environment as the original archive for exact numeric digests.

## Read the delivered records

~~~sh
d=model/candidate_laws/unison_thread/seat_joint
p=model.candidate_laws.unison_thread.seat_joint
python -m "$p.read" | cmp - "$d/results.json"
python -m "$p.predict" | cmp - "$d/prediction.json"
for t in local ordinary phase reach extension variation
do
  python -m "$p.$t" | cmp - "$d/$t.json" || exit 1
done
python -m pytest -q "$d"
(cd Lean && for t in Native Remote Reach Extended
do
  lake env lean "../$d/$t.lean" || exit 1
done)
~~~

The [ordinary L3 scan](ORDINARY.md) uses the earlier
[verified packets](../seat_stock/data/manifest.json).
[Contact tests](test_joint.py) check every load transition,
order on 4, trigger, offer stream and area comparison. The
[phase tests](test_phase.py) independently predict probabilities,
check every active sign, reconstruct a complete delivery per
phase and verify the comparisons. [Further tests](test_followup.py)
verify the set-valued predictions, the extended entropy calculation,
the simultaneous probability bounds, and the paired signs including
all seal outcomes.

## Generate every contact and sign

~~~sh
w=$(mktemp -d)
ldc=../large-defect-collider
python -m "$p.run" "$ldc" "$w/base" "$w/view"
python -m "$p.phase_run" "$ldc" "$w/fresh" "$w/phase_view"
python -m "$p.reach_run" "$ldc" "$w/paired" "$w/reach_view"
for v in view phase_view reach_view
do
  diff -qr "$w/$v" "$d/$v" || exit 1
done
~~~

Each run executes the pinned Collider through settlement and an
independent legal replay, comparing the full log and all tape and
book columns before checking deliveries. The compact outputs are
intended for the specified readings. Use full replay for omitted
columns. No shortened execution supplies a measurement.

* [Contact archive](view/manifest.json) retains every active word,
  appointment, hand sign and winner. Meter columns are closing 3
  and openings 3 and 4. Earlier offers come from the [same
  prefix](../passage/view/manifest.json).
* [Phase archive](phase_view/manifest.json) retains all active
  hand signs and the changed offers. A common digest covers the
  log and all non-hand tape columns with those two values masked.
* [Paired archive](reach_view/manifest.json) also retains the
  final private seal signs for the whole-sphere support check.
  The seals of 0, 319, 105, 107, 110 and 104 are checked directly.
  A receiver reads its own private seal. Private seals elsewhere
  are used for the simulation audit alone.
