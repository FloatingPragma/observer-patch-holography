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
| [Circulation](circulation/sample/manifest.json) | 5 | 1,279 | One ordinary L1 continuation and four conditioned prefixes with ordinary tails |
| [Source test](circulation/fresh/manifest.json) | 16 | 782 | Ordinary neutral L1 starts, no offer selection |
| [Held sphere](circulation/level3/manifest.json) | 1 | 4,388 | Ordinary neutral L3 start, no offer selection |
| [Fresh L3](circulation/level3_repeat/manifest.json) | 1 | 514 | Same three tests on a second neutral start |
| [Held phase test](propagation/held_l3/manifest.json) | 1 | 1,717 | Fresh ordinary L3 with the local predictor fixed |
| [Home 0 forecast](propagation/before_l3/manifest.json) | 1 | 4,128 | Fresh ordinary L3, four local writes ahead |
| [Blind profile](beacon/fresh_l3/manifest.json) | 1 | 4,905 | Fresh ordinary L3 with seven profile predictions fixed |
| [Held steering test](relays/held_l3/manifest.json) | 1 | 4,113 | Fresh ordinary L3 with forecasts fixed before execution |
| **Total** | **255** | **40,395** | Includes Spindle comparisons and repeated starts |

## What the receiver sees

Each native directory holds `home.json` with the preparation and compressed
comparison words, `pass.npz` with the instruments and `versions.npz`
with the hand and journal commitments. The [reader](records.py)
uses the saved files to check execution and deliver packets. It
then works from each receiver's copy. Home numbers 0 and 319
refer to L2. The L1 receivers are 0 and 79. The L3 receivers
are 0 and 1279. A receiver has the shared survey at its seal. It had no advance knowledge of later writes during repair.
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
python -m "$s.circulation.route"
python -m "$s.circulation.read"
python -m "$s.circulation.noise"
python -m "$s.circulation.volume"
python -m "$s.circulation.sources"
python -m "$s.circulation.certificate"
python -m "$s.circulation.induction"
python -m "$s.circulation.wave"
python -m "$s.circulation.gap"
python -m "$s.circulation.compact"
python -m pytest -q model/candidate_laws/unison_shuttle
python -m "$s.exits.test_exits"
python -m "$s.quiet.test_ambiguous"
for proof in Order virial/Virial range/Reach recoil/Kicks cost/Book fringe/Bound redshift/Depth comoving/Balance rest/Rest rest/Aperture rest/Expansion circulation/Growth circulation/Expansion circulation/Step circulation/Curvature propagation/Focus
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
python -m "$s.circulation.run" ../large-defect-collider "$work/circulation"
python -m "$s.circulation.fresh" ../large-defect-collider "$work/fresh"
diff -qr "$work/circulation" model/candidate_laws/unison_shuttle/circulation/sample
diff -qr "$work/fresh" model/candidate_laws/unison_shuttle/circulation/fresh
for panel in initial routes quiet pulse repeat twins rest
do
  python -m "$s.records" "$work/$panel"
done
~~~

The circulation readers print their results. To verify the five
input tapes with the simulator from before the experiment, run
`python -m model.candidate_laws.unison_shuttle.circulation.replay`
in a checkout with Git object `e3e3f705a0`. The replay verifies
the original source digest and supplies only the raw permutations.
The [noise audit](circulation/noise.py) also uses the original
random stream. These are implementation checks outside the
receiver's evidence.

## Repeat the held L3 reading

The [L3 archive](circulation/level3/manifest.json) pins the
three raw files by digest. Its 271 MiB detector file stays
outside Git. Shared workspace copies for the two runs are under
`../runs/shuttle-L3-717002` and `../runs/shuttle-L3-818010`.
To regenerate both, use the same
Collider checkout as above. The readers print JSON. The four
audits compare against the stored reports using receiver 1279.

~~~sh
s=model.candidate_laws.unison_shuttle
work=$(mktemp -d)
python -m "$s.circulation.larger" ../large-defect-collider "$work/level3"
python -m "$s.circulation.joint" "$work/level3"
python -m "$s.circulation.hand" "$work/level3"
python -m "$s.circulation.slope" "$work/level3"
python -m "$s.circulation.neighbor" "$work/level3"
python -m "$s.circulation.sign" "$work/level3"
python -m "$s.circulation.both" "$work/level3"
python -m "$s.circulation.power" "$work/level3"
python -m "$s.circulation.mixed" "$work/level3"
python -m "$s.circulation.audit_l3" "$work/level3"
python -m "$s.circulation.audit_sign" "$work/level3"
python -m "$s.circulation.replicate" ../large-defect-collider "$work/repeat3"
python -m "$s.circulation.replicate" "$work/repeat3"
python -m "$s.circulation.audit_repeat" "$work/repeat3"
python -m "$s.circulation.duration" "$work/level3" "$work/repeat3"
python -m "$s.circulation.smooth" "$work/level3" "$work/repeat3"
python -m "$s.circulation.audit_smooth" "$work/level3" "$work/repeat3"
~~~

The saved records use NumPy 2.3.5. Each manifest pins the file
bytes of its own run. Different floating point libraries can
change a late comparison, especially with feedback. Treat a new
delivery with different commitments as a new history. The
single-spacing control tests the reported decoder windows only.

## Replay the field predictions

The third ordinary L3 archive occupies 107 MiB outside Git at
`../runs/shuttle-L3-919006` in the shared workspace. The
[manifest](propagation/held_l3/manifest.json) and
[receipts](propagation/held_l3/receipts.json) pin the delivery.
To regenerate it continue from the two archives in the previous
section. Supply a new destination. The readers print results.
The audits compare the second receiver with the saved results.
The profile reader checks both deliveries itself.

~~~sh
p=model.candidate_laws.unison_shuttle.propagation
x="$work/level3"
y="$work/repeat3"
z="$work/held3"
python -m "$p.held" ../large-defect-collider "$z"
diff "$z/manifest.json" model/candidate_laws/unison_shuttle/propagation/held_l3/manifest.json
diff "$z/receipts.json" model/candidate_laws/unison_shuttle/propagation/held_l3/receipts.json
for part in read audit order audit_order profile tune test_tune radial audit_radial local audit_local
do
  python -m "$p.$part" "$x" "$y"
done
python -m "$p.bands" "$z"
python -m "$p.audit_local" "$z"
python -m "$p.focus" "$x" "$y" "$z"
python -m "$p.audit_focus" "$x" "$y" "$z"
~~~

For the existing copies set `x=../runs/shuttle-L3-717002`,
`y=../runs/shuttle-L3-818010` and `z=../runs/shuttle-L3-919006`.
Skip the generation command. All three archives are complete
settlements. The chronological predictions use a single
receiver's delivered survey at its seal.

## Replay the single-home comparison

Use the three directories and module prefix from the preceding
section. The new [archive](propagation/before_l3/manifest.json)
occupies 256 MiB outside Git. Set `u=../runs/shuttle-L3-1020040`
for the existing workspace copy and omit the generation step,
or continue in a fresh folder as follows.

~~~sh
u="$work/before3"
python -m "$p.before" ../large-defect-collider "$u"
python -m "$p.home" "$x" "$y" "$z"
python -m "$p.audit_home" "$x" "$y" "$z"
python -m "$p.before" "$u"
python -m "$p.audit_home" "$u"
python -m "$p.axes" "$x" "$y" "$z" "$u"
python -m "$p.test_axes" "$x" "$y" "$z" "$u"
~~~

The reader extracts the three local channels of home 0.
The first two audits reconstruct those observations from the
separate delivery to 1279. The last calculation checks the
directional comparison in another basis.

## Replay the journey from home 0

Use these same four archives for the [route, clock and
electric comparisons](transit/README.md#replay). The last
test uses 1020040 alone. Keep the coordinates in the saved
certificates when checking the forecasts.

The [single transfer and later emission tests](beacon/README.md#replay)
use these four archives and a fifth ordinary L3, 1130007. The
linked commands also check the five additional finite proofs
and reconstruct [five returns](beacon/RETURNS.md) from both copies.

The [all-destination replay](journeys/README.md#replay) reads
these same five settlements. It checks every charge predecessor,
repeated excursions at home 0, clocks and electric moments, then
verifies range and speed bounds offline. It adds no executions
to the table.

The [relay and steering replay](relays/REPLAY.md) uses the
same five deliveries and the separate sixth L3 settlement.
It checks the transfers, electric and loop responses, clock
constraints and first moves of isolated charges.

~~~sh
cd Lean
for proof in Separation Flight Reach
do
    lake env lean "../model/candidate_laws/unison_shuttle/transit/$proof.lean"
done
~~~

The comparisons of [clock memory](hand_test/README.md),
[phase sensitivity](balance_test/README.md),
[transfer effects on loops](neutral/README.md) and
[diamond volumes](diamond_test/README.md) reuse existing deliveries.
Each page gives the checks on its own subset.
The [matched Thread control](../unison_thread/REPLAY.md)
requires a separate Shuttle settlement.
