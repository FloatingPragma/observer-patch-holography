# Replaying the clock and order tests

Use the [Thread environment](../REPLAY.md) at the repository
root. Only regenerating the full settlement requires the pinned
sibling Collider. Numerical optimizers can give different charts.
Check the stored coordinates directly with integer arithmetic.

~~~sh
set -e
d=model/candidate_laws/unison_thread/clock_past
p=model.candidate_laws.unison_thread.clock_past
work=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
python -m pytest -q "$d"
python -m "$p.certify" | cmp - "$d/verified.json"
python -m "$p.patterns" --check
for reader in fresh.audit fresh.four fresh.ticks cones last addresses
do
    target=$(echo "$reader" | tr . /)
    python -m "$p.$reader" | cmp - "$d/$target.json"
done
python -m "$p.repeat.last" last | cmp - "$d/repeat/last.json"
for f in Dimension Return fresh/Ticks fresh/Four
do
    (cd Lean && lake env lean "../$d/$f.lean")
done
~~~

## Fresh start L3-1663001

The [export](fresh/packet.py) retains the delivered active labels,
contact words, hand signs, chart, commitments and extraction hashes.
The raw run stays outside the repository. The later readers start
from the archived prior fits. [Tests](fresh/test_charts.py) verify
every pair against the actual path graph. A null numerical result
means that no certificate was found in the stated search.

~~~sh
python -m "$p.fresh.run" ../large-defect-collider "$work/full"
python -m "$p.fresh.packet" "$work/full" "$work/view"
diff -qr "$work/view" "$d/fresh/view"
python -m "$p.fresh.read" select | cmp - "$d/fresh/panel.json"
python -m "$p.fresh.read" fit > "$work/fits.json"
for h in 0 1279
do
    python -m "$p.fresh.axis" "$h" > "$work/axis-$h.json"
    python -m "$p.fresh.lapse" "$h" six > "$work/lapse-$h-six.json"
done
python -m "$p.fresh.lapse" 1279 five > "$work/lapse-1279-five.json"
for k in five six
do
    for reader in pair moving unit marked
    do
        python -m "$p.fresh.$reader" "$k" > "$work/$reader-$k.json"
    done
    for distance in 7.999 0
    do
        python -m "$p.fresh.delay" "$distance" "$k" > "$work/delay-$distance-$k.json"
    done
done
~~~

The delay reader's zero setting identifies a separate one-move
control. A positive setting fixes the separation. The 7.999
six-source result is [delay.json](fresh/delay.json).

## Earlier deliveries

Use the [ordinary L3 archive](../one_write/REPLAY.md) and
[Compass archive](../compass/REPLAY.md), adjusting raw paths
as needed. The compact clock reader also uses the
[trip calibration](../ring_scale/REPLAY.md).

~~~sh
raw=../runs/thread-one-write-162-large
python -m "$p.pack" "$raw" "$work/prefix"
python -m "$p.order" "$raw" "$work/full-order"
for f in records.npz source.json
do
    cmp "$d/$f" "$work/prefix/$f"
done
for f in order.npz order_source.json
do
    cmp "$d/$f" "$work/full-order/$f"
done
python -m "$p.history" "$raw" | cmp - "$d/history.json"
python -m "$p.alias" "$raw" | cmp - "$d/alias.json"
python -m "$p.repeat.read" ../runs/thread-compass-157 | cmp - "$d/repeat/receivers.json"
~~~

The remaining readers use the saved reports.

~~~sh
python -m "$p.read" > "$work/result.json"
python -m "$p.control" > "$work/six.json"
python -m "$p.centre" > "$work/main.json"
python -m "$p.extend" > "$work/wide.json"
for reader in order sharp curvature dimension route
do
    python -m "$p.$reader" > "$work/$reader.json"
done
python -m "$p.mixed" versions 5 100000 > "$work/versions5.json"
for mode in contacts versions
do
    python -m "$p.mixed" "$mode" 6 2000000 > "$work/$mode"6.json
    python -m "$p.hill" "$mode" 100 > "$work/hill-$mode.json"
done
python -m "$p.repeat.last" selection | cmp - "$d/repeat/selection.json"
python -m "$p.repeat.last" chart > "$work/repeat-chart.json"
python - "$work" <<'PY'
from pathlib import Path
import sys, json
from model.candidate_laws.unison_thread.clock_past import centre, extend, dimension, hill, mixed, order, pack
from model.candidate_laws.unison_thread.clock_past.fresh.read import graph
folder = Path(sys.argv[1])
def save(name, obj):
    (folder / (name + ".json")).write_text(json.dumps(obj, indent=1) + "\n")
save("trip", centre.report("trip"))
save("holdout", extend.run(True))
doc = json.loads((pack.HERE / "last.json").read_bytes())
save("last-chart", dimension.embed(graph(doc), doc["anchors"]))
info, packet, _ = order.packet()
for mode in ("contacts","versions"):
    first = hill.report(mode, 1)
    points = [(t, h) for t, h, sign in first["events"]]
    save(mode+"-chart", dimension.embed(mixed.check(info, packet, mode, points),points))
PY
~~~

See also the [common-turn reader](../switch55/README.md),
[action weights](../coasting_weight/README.md) and
[three-contact comparison](../contact_altitude/README.md).
