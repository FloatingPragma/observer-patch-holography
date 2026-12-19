# Reproduce the Shuttle comparisons

Most runs start with a random sphere of 320 homes at L2.
The neutral pairs use 80 homes at L1.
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
| [Fresh meters](pulse/sample/manifest.json) | 24 | 2,367 | Route preparations with new post-release readings |
| [Repeat](repeat/sample/manifest.json) | 24 | 2,536 | Further unmodified random starts |
| [Twins](twins/sample/manifest.json) | 32 | 2,372 | Sixteen neutral L1 starts with two futures each |
| [Interference](fringe/sample/manifest.json) | 32 | 2,372 | Same neutral starts and continuations with extra detectors |
| [Rests](rest/sample/manifest.json) | 32 | 1,970 | Fresh neutral starts, native instruments only |
| **Total** | **228** | **18,569** | Includes Spindle comparisons and repeated starts |

## What the receiver sees

Each native directory holds `home.json` with the preparation and compressed
comparison words, `pass.npz` with the instruments and `versions.npz`
with the hand and journal commitments. The [reader](records.py)
uses the saved files to check execution and deliver packets. It
then works from each receiver's copy. Home numbers 0 and 319
refer to L2. The L1 receivers are 0 and 79. A receiver has the shared survey at its
seal. It had no advance knowledge of later writes during repair.
The conditional forecasts reconstruct earlier available inputs
from that survey. The clock of each origin counts its own writes.

The interference runs share their identical native files with
Twins. Each additional `counts.npz` contains two link counts,
one corner count per circuit and the receiving homes’ journal
commitments. The [extra delivery](fringe/journal.py) verifies
each local seal. The final clock test also requires owner
disclosures outside the shared survey.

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
python -m "$s.balance.work"
python -m "$s.exchange.read"
python -m "$s.late.read"
python -m "$s.virial.read"
python -m "$s.range.read"
python -m "$s.pulse.read"
python -m "$s.recoil.read"
python -m "$s.outgoing.read"
python -m "$s.outgoing.model"
python -m "$s.repeat.read"
python -m "$s.cost.read"
python -m "$s.cost.robust"
python -m "$s.twins.read"
python -m "$s.twins.end"
python -m "$s.twins.joint"
python -m "$s.twins.split"
python -m "$s.turn_test.read"
python -m "$s.fringe.journal"
python -m "$s.fringe.read"
python -m "$s.fringe.forecast"
python -m "$s.redshift.read"
python -m "$s.comoving.read"
python -m "$s.comoving.correction"
python -m "$s.rest.read"
python -m "$s.rest.current"
python -m "$s.rest.distance"
python -m "$s.rest.overlap"
python -m "$s.rest.one"
python -m "$s.rest.views"
python -m pytest -q model/candidate_laws/unison_shuttle
python -m "$s.exits.test_exits"
python -m "$s.quiet.test_ambiguous"
for proof in Order virial/Virial range/Reach recoil/Kicks cost/Book fringe/Bound redshift/Depth comoving/Balance rest/Rest rest/Aperture rest/Expansion
do
  (cd Lean && lake env lean "../model/candidate_laws/unison_shuttle/$proof.lean")
done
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
python -m "$s.pulse.run" ../large-defect-collider "$work/pulse"
python -m "$s.repeat.run" ../large-defect-collider "$work/repeat"
python -m "$s.twins.run" ../large-defect-collider "$work/twins"
python -m "$s.fringe.run" ../large-defect-collider "$work/fringe"
diff -qr -x receipts.json "$work/fringe" model/candidate_laws/unison_shuttle/fringe/sample
python -m "$s.rest.run" ../large-defect-collider "$work/rest"
for panel in initial routes quiet pulse repeat twins rest
do
  python -m "$s.records" "$work/$panel"
done
~~~

The saved records use NumPy 2.3.5. Each manifest pins the file
bytes of its own run. Different floating point libraries can
change a late comparison, especially with feedback. Treat a new
delivery with different commitments as a new history. The
single-spacing control tests the reported decoder windows only.
