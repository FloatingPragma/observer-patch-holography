# Reproduce the energy, entropy and volume tests

Use the [Thread environment](../REPLAY.md) at the repository root.
The source of each measured outcome is a full Thread settlement
at level 2. NumPy 2.3.5 and the original numerical environment
are needed for bytewise comparisons. The Node runner uses the
[pinned sibling Collider kernel](../caps/repeat.py).

## Read and verify the receipts

~~~sh
d=model/candidate_laws/unison_thread/seat_stress
p=model.candidate_laws.unison_thread.seat_stress
python -m "$p.forecast" | cmp - "$d/ordinary.json"
for t in matched cross flow innovation volume radii larger
do
  python -m "$p.$t" | cmp - "$d/$t.json" || exit 1
done
python -m pytest -q "$d"
(cd Lean && for t in Area Balance Causal Cross Flow Innovation Radii
do
  lake env lean "../$d/$t.lean" || exit 1
done)
~~~

The [two-radius checks](test_radii.py) verify the slope on
every edge and the probability of each active sign before
comparing with the native computation. The extra use of the
native instrument in these tests is an audit only.

The compact [ordinary archive](view/manifest.json) includes
the first 24 writes of the load reports and appointments,
the initial offer differences and the measured loop components
used in the prediction test. The [full-history measurement](innovation.py)
replays the entire histories from the identified openings. The
[matched reader](matched.py) recovers additional columns from
[the earlier contacts](../seat_joint/view/manifest.json)
and one of each of the [ten phase settings](../seat_joint/phase_view/manifest.json).
It accepts only an identical full digest and the recorded
receiver seals. The [new receiver checks](matched.json)
at 109 and 110 reconstruct additional deliveries from those
same complete histories.

[The first cross](cross_view/manifest.json) contains 56
histories, eight of which reproduce the earlier masks exactly.
[The other direction](volume_view/manifest.json) adds 48.
Each prefix retains the first three load and sign histories,
offers through 4, loops through 4 and closes through 3.
The second archive also includes the local test inputs on 4–5.
[The volume reader](volume_run.py) checks the additional
receiver at 110. A receiver number, seed, hash or treatment
label never enters a prediction of a hidden loop or opening
measurement. Geometry, orientation, scales and the treatment
design are supplied.

## Repeat every new run

~~~sh
w=$(mktemp -d)
ldc=../large-defect-collider
python -m "$p.settle" "$ldc" "$w/ordinary" "$w/view"
python -m "$p.cross_run" "$ldc" "$w/first" "$w/cross_view"
python -m "$p.volume_run" "$ldc" "$w/second" "$w/volume_view"
for v in view cross_view volume_view
do
  diff -qr "$w/$v" "$d/$v" || exit 1
done
~~~

The execution order is initialization, full repairs on the
Collider through consent, independent full legal replay and
equality check, verification of versions and delivery at
each named receiver, then compact export. The full digest
covers the entire log, all meter arrays and the hand and
version book. Only the authenticated delivered columns enter
the readers. Agreement of these two legal orders does not
prove invariance under every possible service schedule.

[The ordinary audit](test_ordinary.py) independently decodes
from the other endpoint and checks a late change of the
offers. [The crossed audit](test_cross.py) verifies the
committed local histories through 3. [The cost checks](test_stress.py)
verify the independent detector noise and control contrasts.
[The volume check](test_volume.py) verifies a separate
instrument, all 104 complete deliveries, and the two
fixed-volume directions.
