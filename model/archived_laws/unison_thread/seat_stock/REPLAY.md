# Reproducing the seat comparisons

Use the [Thread environment](../REPLAY.md) from the repository root.
The [ordinary four-seat reader](OBSERVED.md#replay) has separate
instructions for rechecking its three original L3 archives.

## Read the evidence without rerunning a settlement

~~~sh
set -e
p=model.candidate_laws.unison_thread.seat_stock
d=model/candidate_laws/unison_thread/seat_stock
python -m "$p.observed" | cmp - "$d/data/results.json"
for r in eight refresh second
do
    python -m "$p.$r" | cmp - "$d/$r.json"
done
python -m pytest -q "$d"
(cd Lean && lake env lean "../$d/SeatOrder.lean")
~~~

[Setting manifest](eight_view/manifest.json) · [128 measurements](eight_view/recordings.zip)
· [Refresh manifest](refresh_view/manifest.json) · [256 measurements](refresh_view/recordings.zip)

Each manifest binds the plan, kernel, original delivery, settings,
compact packet hashes, four seals and the digest of the full calculation.
Each member contains all active words, partner orders, hand signs and
packed winners through settlement. The first panel keeps meter columns
through write 6. The fresh panel keeps the seven opening pairs and the
closing readings on 5. Retained columns alone cannot verify every later
meter, the complete seal chain or omitted random draws.

## Full replay

Use Node and the sibling Collider Git checkout with the
[runner's pinned kernel](../caps/repeat.py). Each run executes
every repair and delivery, then checks the full log, tape and book
against the other legal order. There is no change to the law,
stopping rule, hand evolution or active read criterion.

~~~sh
w=$(mktemp -d)
ldc=../large-defect-collider
python -m "$p.eight_run" "$ldc" "$w/original" "$w/eight_view"
python -m "$p.refresh_run" "$ldc" "$w/refresh" "$w/refresh_view"
diff -qr "$w/eight_view" "$d/eight_view"
diff -qr "$w/refresh_view" "$d/refresh_view"
~~~

Byte comparisons assume the generation environment. The [eight-seat
test](test_eight.py) checks the previous ordinary delivery, custody
up to the seats, the native split, priority and settling. The [fresh
test](test_refresh.py) independently reads the two observers and checks
the replacement draws. [Geometry tests](test_geometry.py) recompute
the ranks and integrate the volume before solving again for a moving
rim. They check the information calculation under its stated assumptions.
