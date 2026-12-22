# Reproduce the Thread observer tests

From the repository root use the project Python environment with
NumPy (here 2.3.5), SciPy and pytest. No simulation is needed to
recompute the local scores from the saved measurements.

~~~sh
p=model.candidate_laws.unison_thread.local_signal
d=model/candidate_laws/unison_thread/local_signal
python -m "$p.read"
python -m "$p.reply"
python -m "$p.twin"
python -m "$p.local"
python -m "$p.fresh"
python -m "$p.offset"
python -m pytest -q "$d"
(cd Lean && lake env lean "../$d/Monotone.lean")
~~~

## Complete execution

Use Node, Git and the Collider with the pinned object in the
[manifest](view/manifest.json). The first five panels execute the
actual [Thread settlement](../law.py) and a late legal replay.
There is no early cutoff. Both orders must agree on all journal
entries, detector columns and version records before scoring.
Home 0 and the last home verify matching active histories at
their separate seals. The matched experiment and the further
individual field tests also verify the named receiver. No seed,
hash or stop date is supplied to a local predictor.

| Source | Starts | Full forward executions | Preparation |
|---|---:|---:|---|
| [Ordinary](view/manifest.json) | 536 | 536 | No input changes |
| [Replies](feedback_view/manifest.json) | 2,560 | 2,560 | Twelve ordered pairs on write 2 in the prepared arm only |
| [Twins](twin_view/manifest.json) | 256 | 768 | Three settings for one pair per start |
| [Fresh field readings](fresh_view/manifest.json) | 3 | 3 | Ordinary L3 |
| [Four-station timing](../signal_clock/tetra_view/manifest.json) | 1 known | 3 | Three additional single-pair reversals |

The three [archived home-0 readings](one_view/manifest.json) and
[two further receivers](offset_view/manifest.json) use existing
fully settled Thread deliveries. Their original full-file hashes
and both seals are checked on extraction. They add no new starts.

The compressed archives retain the comparison columns required by
the readers. A packet hash checks its contents. The receipts and
full simulation digests let a rerun check the rest. The packet
alone cannot verify every omitted repair. For full reproduction
with the same versions use new paths for all destinations.

~~~sh
set -e
p=model.candidate_laws.unison_thread.local_signal
d=model/candidate_laws/unison_thread/local_signal
t=model.candidate_laws.unison_thread
w=$(mktemp -d)
ldc=../large-defect-collider
python -m "$p.settle" "$ldc" "$w/ordinary"
python -m "$p.packet" "$w/ordinary" "$w/view"
python -m "$p.feedback" "$ldc" "$w/feedback"
python -m "$p.twin_run" "$ldc" "$w/twin"
python -m "$p.fresh_run" "$ldc" "$w/fresh_view"
python -m "$t.run" "$ldc" "$w/confirm"
python -m "$t.clock_past.fresh.run" "$ldc" "$w/base"
python -m "$t.signal_clock.tetra_run" "$ldc" "$w/base" "$w/tetra_view"
python - "$w" <<'PY'
import sys
from pathlib import Path
from model.candidate_laws.unison_thread.local_signal import (
    packet, feedback, twin_run, offset, one_home)
w = Path(sys.argv[1])
packet.pack(w/"feedback", w/"feedback_view", feedback.BOOK)
packet.pack(w/"twin", w/"twin_view", twin_run.BOOK)
one_home.run(w/"confirm", w/"base", w/"one_view")
offset.export(w/"confirm", w/"offset_view")
PY
for panel in view feedback_view twin_view fresh_view one_view offset_view
do
    diff -rq "$d/$panel" "$w/$panel"
done
diff -rq "$d/../signal_clock/tetra_view" "$w/tetra_view"
~~~

The forward service uses the pinned Collider kernel. The late
replay uses the independently ordered Python service. They share
the Thread evolution and instruments. The [reply driver](feedback.py)
reads the first committed report before ordering fresh pairs.
The replay applies saved exchange masks through the standard
offer interface. The [twin driver](twin_run.py) also reflects
one first pair on two arms in both executions. The independent
[mask checks](test_reply.py) and [numerical integration](test_reader.py)
check the assignments. Numerical digests can depend on the
platform. Receipt agreement within and between service orders
is mandatory on every run.
