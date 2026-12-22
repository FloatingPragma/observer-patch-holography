# Reproduce the clock and source comparisons

Use the [Thread environment](../REPLAY.md) at the repository root.
Keep the sibling Collider checkout with the pinned commit in the
[manifest](view/manifest.json). The [settlement runner](../run.py)
compares two complete legal orders and both seals. The [export](../passage/settle.py)
audits all files before cropping matched receiver reports. To
repeat the full experiment in a new directory use

~~~sh
set -e
p=model.candidate_laws.unison_thread
d=model/candidate_laws/unison_thread/compass
work=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m "$p.compass.archive" run ../large-defect-collider "$work/full"
python -m "$p.compass.archive" export "$work/full" "$work/view"
diff -qr "$work/view" "$d/view"
python -m "$p.compass.late" export "$work/full" "$work/late_view"
diff -qr "$work/late_view" "$d/late_view"
python -m "$p.compass.late_check" "$work/full"
python -m "$p.compass.second" export "$work/full" "$work/second_view"
diff -qr "$work/second_view" "$d/second_view"
python -m "$p.compass.second_check" "$work/full"
python -m "$p.compass.priority_check" "$work/full" > "$work/priority.json"
cmp "$work/priority.json" "$d/priority.json"
~~~

The compact views are numerical evidence and contain no hidden
simulator arrays. The early export has the measured hand signs
in a separate array. The [forecast reader](archive.py) opens
only the header, appointment labels and two endpoint readings.
`blind` builds the probabilities, calibration and test weights.
`score` reads the frozen calibration on disk and then the signs.
The later export retains the three predicted components, the
projected measurements and the remaining squared meter norm per
close. The independent check goes back to both full deliveries.

For the [two older vacancy comparisons](CROSS.md), use the
included short settlement and regenerate the longer one as in
[the original instructions](../radial/REPLAY.md). Its destination
must end in `confirm`. Reuse the same directory for the new export.

~~~sh
python -m "$p.run" ../large-defect-collider "$work/confirm"
python -m "$p.compass.cross" export "$work/confirm" "$work/cross_view"
diff -qr "$work/cross_view" "$d/cross_view"
~~~

For the readers alone use the included verified views.

~~~sh
for reader in blind score action diamond late balance free_zero cross second
do
    python -m "$p.compass.$reader" > "$work/$reader.json"
done
cmp "$work/blind.json" "$d/calibration.json"
cmp "$work/score.json" "$d/results.json"
python -m pytest -q "$d" "$d/../shell" "$d/../aperture" "$d/../clock_source"
for proof in Orbit Balance Diamond
do
    (cd Lean && lake env lean "../$d/$proof.lean")
done
~~~

Byte comparisons refer to the original environment. Check
numerical tolerances, signs, eigenspace orientation, hashes and
the complete simulations if versions differ. The compact files
alone cannot certify settlement. The Lean checks concern finite
identities. They do not certify the simulator, numerical linear
algebra, statistical calibration or geometry.
