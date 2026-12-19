# Reproducing the source, release and clock comparisons

Run the commands from the repository root in the
[Thread environment](../REPLAY.md) with the pinned
[Python requirements](../../../../requirements.txt). The angle
bounds use python-flint. The Lean check uses the repository's
Lean project with Mathlib available.

## Read the archived measurements

The committed files suffice for the four reports, the tests and
the finite [steering proof](Steering.lean). The commands below
compare output byte for byte. Floating-point output can vary in
the last digits across platforms. The tests include numerical
tolerances.

~~~sh
set -e
p=model.candidate_laws.unison_thread.source_release
d=model/candidate_laws/unison_thread/source_release
python -m pytest -q "$d"
python -m "$p.read" | cmp - "$d/report.json"
python -m "$p.clock.read" | cmp - "$d/clock/report.json"
python -m "$p.paired" | cmp - "$d/paired.json"
python -m "$p.angle_bound" | cmp - "$d/bounds.json"
(cd Lean && lake env lean "../$d/Steering.lean")
~~~

| L1 preparation | Complete settlements | Retained measurements | Verified receivers |
|---|---:|---|---|
| [Release](view/manifest.json) | 816 | [First three writes](view/recordings.zip), with loop and closing readings through write 2 | 0, 4, 12, 79 |
| [Stationary hand](clock/view/manifest.json) | 96 | Full logs, meter arrays and version records, including seals | 0, 4, 12, 13, 15, 79 |
| [Paired clock and release](paired_view/manifest.json) | 1,440 | [First three writes](paired_view/records.npz), with loop and closing readings through write 2 | 0, 4, 12, 13, 15, 79 |

In both window archives the initial loads and ballots accompany
the appointments, words, hand readings and offer pairs for all
80 homes. The runners take these columns from the active history
delivered to home 12. Each manifest retains the complete run
digests and the listed receivers' seals. The windows alone cannot
verify omitted later writes. The [stationary reader](clock/read.py)
rechecks the full deliveries from the saved histories.

## Regenerate from initialization

Use Node and a sibling Collider checkout containing Git revision
`1510d6f5e11f963990f80451bf813f30eab4ccac`. The shared
[runner](../caps/repeat.py) extracts `docs/arc/kernel/sphere.js`
at that revision and checks its SHA-256 against the pin. Each
preparation runs Thread to consent and seal, compares the full
journal and every array against a second legal execution in late
order, and checks the deliveries before saving measurements.
Several preparations share draws. The table counts settlements,
including the different settings on one opening.

Keep the shell variables above and use new scratch paths. Pass
the paired archive destination explicitly as the third argument.

~~~sh
w=$(mktemp -d)
ldc=../large-defect-collider
python -m "$p.run" "$ldc" "$w/release"
python - "$w" <<'PY'
from pathlib import Path
import sys
from model.candidate_laws.unison_thread.local_signal import packet
from model.candidate_laws.unison_thread.source_release import run

w = Path(sys.argv[1])
packet.pack(w / "release", w / "view", run.BOOK)
PY
python -m "$p.clock.run" "$ldc" "$w/clock"
python -m "$p.paired_run" "$ldc" "$w/paired" "$w/paired_view"
diff -qr "$w/view" "$d/view"
diff -qr "$w/clock" "$d/clock/view"
diff -qr "$w/paired_view" "$d/paired_view"
~~~

The [release plan](PLAN.md), [loop forecast](PHASE_PLAN.md),
[stationary plan](clock/PLAN.md) and [paired plan](PAIRED_PLAN.md)
are recorded in commits `301f99313`, `9e550bb94`, `7b8062cbd` and
`a1f421e0b`, respectively. The [analytic calculation](ANALYTIC.md)
and the [angle enclosure](angle_bound.py) use the stated
preparations and add no settlements.
