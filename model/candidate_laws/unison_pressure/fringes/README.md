# Weighing a Pressure packet with two hand frequencies

On four fresh spheres the two first step probes resolve
**151 cycles on 59 tracks** with the Spindle hand. Nine
tracks also admit a separate reconstruction from the
mechanical receipts alone. All nine agree. Only one of the
nine gives a direct stationary reading. Loom leaves at least
190 possible pairs per cycle with the same detector.
The final law remains open.

The [counting proof](COUNTING.md) explains why one turn per
opposite ticket gives a phase rate proportional to the
rest reading. It also gives the restrictions under which
that count is forced and a finite example of nonuniqueness.

## 1 · Substrate

Use [Unison Pressure](../README.md) with its unforced opening
and field response. Each passing entry compares once with
every entry of the opposite list. Give a separate probe
the native free rotation at each comparison. One instrument
reads only the first transmission of each leg. Another
carries the phase across the complete cycle. Prepare fresh
probes on each of the first three cycles. They do not steer,
supply work or change the main hand.

These are extra measurements with a supplied phase reference.
The earlier Pressure archives do not contain them. The
[direct service](probe.py) visits each opposite ticket and
applies a five dimensional matrix per comparison. The
independent service uses the two eigenvalue differences and
the separately transported counts. Both use the same
random draws for replay. The code samples each binary result.
It keeps the count of positive signs plus one so that zero
means a missing read.

## 2a · Observer measurements and effective quantum fields

Observers 0 and the last home receive the complete active
records after consent. Follow a track only until a simultaneous
meeting or opposed crossing. Within that track associate
the pulses by order. The [inversion](audit.py) sees only
two sets of four pointer counts, the frequency calibration
and the budget. It withholds the entire cycle probe,
durations, ranges and receipts. Check the squared rest
reading against a prefix of independent mechanical receipts
when their cumulative comparisons have rank two.

Each cycle requires twelve ensembles of 131,072 signs.
The simultaneous 99 percent error bound is per release in
the ideal independent detector model. The two hand choices
have the same trajectories. The Loom calculation retains all
allowed pairs. Their lengths agree modulo twelve in each
direction, so the complete cycle phase can agree even when
the rest reading remains ambiguous.

| Booking | Births | Tracks | Cycles | Stationary cycles | Mechanical checks | Possible Loom pairs |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 58192 | 10 | 6 | 16 | 4 | 1 | 190 to 210 |
| 59192 | 9 | 7 | 16 | 10 | 1 | 190 to 210 |
| 58193 | 25 | 19 | 53 | 22 | 4 | 3,160 to 3,240 |
| 59193 | 42 | 27 | 66 | 24 | 3 | 3,160 to 3,240 |

The Spindle inversion gives one pair per cycle. The complete
cycle signs agree within the stated bound in all 151 cases.
Complete erasure predicts zero mean in both quadratures and
misses all 151. A free turn per transmission misses 106.
The other 45 remain tied in this comparison. These two
rivals predict the detector means analytically.

### Which reading agrees with both the field response and a stop?

On Level 1 booking 59192, home 18 at mark 73 starts a packet.
The sign readings give lengths four and one, two and two,
then one and four. The periods are five, four and five.
The two successive offers on the reverse side are one and
two. The refunds are two and one. They give a squared rest
reading of 16. The same packet gives four directly on the
stationary cycle. At that stop its two directional step
probes both give two turns per transmission.

The nine squared rest readings from the joint comparison
are 16, 24, 32, 48, 72, 96, 120, 240 and 504 in squared
ticket units. They are all different. The observations
therefore do not reproduce the same species across those
nine preparations. The one reading of four cannot be
assigned to an electron.

## 2b · Emergent consensus universe

Ten test tracks change period within the three cycle window.
The phase calculation accounts for 12 changes of period
and 30 changes of signed drift. Echo ranges agree on 149
cycles. In 58192 at home 26, mark 406, the first two
cycles give displacements of 13 along the route and
shortest ranges of seven. A direct interval claim fails
on those cycles.

The probe measures comparisons on a routed body.
It does not establish a freely propagating bulk field,
the cost of the field source or a clock common to
all physical devices. There is no phase dependent
scattering signal in the Pressure law.

## Replay

The Level 1 pilot uses 6092 and 7092 and resolves 35
cycles on 14 tracks with the Spindle hand. The table
uses fresh Level 1 bookings 58192 and 59192 and Level 2
bookings 58193 and 59193. Use the same environment and
clean Collider checkout as the [pressure test](../README.md).
The [manifest hashes](../manifests.json) distinguish the
two sets of detector records from the ordinary releases.
Use fresh output directories from the OPH root.

```sh
m=model.candidate_laws.unison_pressure.fringes
for p in pilot live
do
  python -m "$m.release" "probe-$p" "$LDC" "$p"
  python -m "$m.audit" "probe-$p" "$p"
done
```
