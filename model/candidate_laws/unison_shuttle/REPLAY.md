# Reproduce the Shuttle comparisons

Every saved execution starts with a random sphere of 320 homes.
The forward service uses the [Collider adapter](../unison_spindle/repair.mjs)
on every pass and the [runner](run.py) repeats the full law under
late legal service. It checks all comparison words, loads, meters,
addresses, hand signs and versions through delivery. The controlled
runs share random inputs. Some repeat the same natural history.
Counts of executions are separate from counts of independent starts.

| Archive | Executions | Active writes across runs | Contents |
|---|---:|---:|---|
| [Initial](sample/manifest.json) | 48 | 3,835 | Eight starts, both laws, quiet and two field pulses |
| [Routes](relay/sample/manifest.json) | 24 | 2,367 | Same eight starts, two paths and one even control |
| [Quiet](quiet/sample/manifest.json) | 12 | 750 | Twelve new starts without interventions |

## What the receiver sees

Each directory holds `home.json` with the preparation and compressed
comparison words, `pass.npz` with the instruments and `versions.npz`
with the hand and journal commitments. The [reader](records.py)
uses the saved files to check execution and deliver packets. It
then works from each receiver's copy. Home numbers 0 and 319
refer to this level. A receiver has the shared survey at its
seal. It had no advance knowledge of later writes during repair.
The conditional forecasts reconstruct earlier available inputs
from that survey. The clock of each origin counts its own writes.

## Read the saved files

From the repository root with the Python environment installed,
use the following commands. The readers regenerate the reports
beside their source. The tests reopen the archives.

~~~sh
s=model.candidate_laws.unison_shuttle
python -m "$s.response"
python -m "$s.exits.read"
python -m "$s.cycles.work"
python -m "$s.arrivals.read"
python -m "$s.optics.read"
python -m "$s.relay.prepare"
python -m "$s.relay.read"
python -m "$s.relay.loops"
python -m "$s.relay.turn"
python -m "$s.current.read"
python -m "$s.quiet.read"
python -m "$s.quiet.forward"
python -m "$s.quiet.ambiguous"
python -m "$s.hands.read"
python -m "$s.clock_path.read"
python -m pytest -q model/candidate_laws/unison_shuttle
python -m "$s.exits.test_exits"
python -m "$s.quiet.test_ambiguous"
(cd Lean && lake env lean ../model/candidate_laws/unison_shuttle/Order.lean)
~~~

## Run the repair again

Provide an existing Collider checkout with commit
`1510d6f5e11f963990f80451bf813f30eab4ccac` and Node.js.
The runner extracts the kernel from Git into a temporary directory
and verifies SHA-256
`58d981a28455cb991acc2d999dd9b5616986d671506c8997127ec7b98f4688a2`.
Use a fresh output directory. Route settings come from
[the pilot deliveries](relay/settings.json).

~~~sh
s=model.candidate_laws.unison_shuttle
work=$(mktemp -d)
python -m "$s.run" ../large-defect-collider "$work/initial"
python -m "$s.relay.run" ../large-defect-collider "$work/routes"
python -m "$s.quiet.run" ../large-defect-collider "$work/quiet"
for panel in initial routes quiet
do
  python -m "$s.records" "$work/$panel"
done
~~~

The saved records use NumPy 2.3.5. Each manifest pins the file
bytes of its own run. Different floating point libraries can
change a late comparison, especially with feedback. Treat a new
delivery with different commitments as a new history. The
single-spacing control tests the reported decoder windows only.
