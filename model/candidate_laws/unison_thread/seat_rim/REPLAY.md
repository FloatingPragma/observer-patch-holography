# Reproduce the comparisons

Use the [Thread environment](../REPLAY.md) at the repository root.
These commands read only the archived reports.

~~~sh
d=model/candidate_laws/unison_thread/seat_rim
p=model.candidate_laws.unison_thread.seat_rim
python -m "$p.read" | cmp - "$d/results.json"
for t in partition replication scale pair deadline front
do
  python -m "$p.$t" | cmp - "$d/$t.json" || exit 1
done
python -m pytest -q "$d" "$d/../seat_repeat" "$d/../seat_range"
(cd Lean && lake env lean "../$d/CompareRim.lean" && lake env lean "../$d/RadiusGain.lean")
~~~

The [ordinary comparison](../seat_repeat/README.md)
and [elapsed time study](../seat_range/README.md) have their own
replays. The [timing repeat](REPEAT_PLAN.md) starts from the same
opening with a separate stream. The [two-home question](PAIR.md)
is a retrospective reading of the first archive.

## Generate every history

Use Node and the sibling Collider checkout with the
[pinned kernel](../caps/repeat.py). For byte comparison use the
generation environment.

~~~sh
w=$(mktemp -d)
ldc=../large-defect-collider
python -m "$p.run" "$ldc" "$w/first" "$w/view"
python -m "$p.partition_run" "$ldc" "$w/checks" "$w/partition_view"
python -m "$p.repeat_run" "$ldc" "$w/repeat" "$w/repeat_view"
for v in view partition_view repeat_view
do
  diff -qr "$w/$v" "$d/$v" || exit 1
done
~~~

See the [first](view/manifest.json), [interval](partition_view/manifest.json)
and [repeat](repeat_view/manifest.json) manifests. Each records the
settings, active length, strict repairs, receiver seals, full digest
and file digest. The archives retain all active contact words, orders,
hand signs and winner directions. Opening values are kept for the
selected pairs on 5 and 6 and closing values for 5. For omitted
numeric readings and a check of the full deliveries use the
generation commands. The runners compare an alternate legal replay
before writing each receipt. The [first](test_trials.py),
[interval](test_partition.py) and [repeat](test_replication.py)
audits independently check inputs and endpoint comparisons.
