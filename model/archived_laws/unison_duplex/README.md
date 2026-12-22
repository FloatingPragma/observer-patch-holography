# Can receivers follow a clock through other waves?

**Yes, on these openings of Unison Duplex.** Two receivers
can reconstruct each move and count each complete oscillation
from the total electric currents, even when the waves overlap.
The same records expose a limit on weighing this clock.
Its oscillation contributes to the electric cost but drops
out of the bid for a move. The final law remains open.

Duplex adds separate emissions and returns to a repair with
the Spindle hand or the Loom hand. It changes the electric
field. These readings belong to Duplex alone. Compare the
[spreading signals](../unison_opposed/FLIGHT.md) of the
other construction.

## 1 · Substrate

The [law](law.py) stores two complex numbers per port.
Each release uses the full parent settlement. Each comparison
either rotates a pair or exchanges whole outgoing triplets
on mutual consent. The field receives the current and sets
the phases of the next comparison. The added signal has no
vote on settlement. A [local calculation](CLOCK.md) proves
the isolation of each cycle on the following openings.

* In the ordinary release each home opens with its ternary
  load less one on all three outgoing ports. Either nonzero
  sign launches one unit. The sign sets the phase. Both
  carry the same charge.
* The held release disables motion on that same opening.
* In the single release only home 0 sends one positive unit.
  Its neighbours start silent.

The power and voltage comparisons resolve millionths.
A separate return entry, the phase update on its contact,
the vacancy rule and the exchange of a full unit are design
choices. Identifying a continuing signal relies on them.

## 2a · Observer measurements and effective quantum fields

Home 0 and home 79 at Level 1, or home 0 and home 319 at
Level 2, read the delivered histories independently. Both
receive the same comparisons. They are two deliveries of
one experiment. At each home the added instruments report
the signed opening once, voltage before and after the wave,
the net wave current and link phases on each contact,
total wave power and the coherent mean of the three sums
of emission and return. The [reader](read.py) gets no
identifier, direction specific power, move flag or simulator
trajectory.

The [current reader](radial.py) uses the contacts, openings
and net currents alone. It distinguishes whole moves from
local circulation and measures the number of comparisons
in a cycle without receiving the turn angle. One vacant
center fixes a common offset. All reported uncertainty
bounds in this inversion come from rounding the meters.
The largest bound on any single spoke in the ordinary runs
is below 0.001174. The recovered nonzero readings admit
a quarter on Spindle and a third on Loom.

For each transaction a second calculation predicts the
matches from earlier positions and cycles and the present
voltage bids. The measured moves agree in every case. The
lower bound on the saving in half the squared voltage is
positive on every accepted move. The reader also predicts
the withheld total power and coherent mean from the paths,
the hand and the measured link phases. These are simultaneous
checks with specified inputs. The future links are unknown.

| Hand | Level and seed | Launches | Moved and cycled | Moves | Complete cycles | Overlaps | Disagree with continuous advance |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Spindle | 1, 63192 | 25 | 22 | 223 | 226 | 561 | 486 |
| Spindle | 2, 81193 | 73 | 72 | 1,486 | 1,965 | 4,438 | 4,331 |
| Spindle | 2, 93193 | 99 | 93 | 1,263 | 1,500 | 3,719 | 3,445 |
| Loom | 1, 63192 | 25 | 24 | 238 | 340 | 277 | 0 |
| Loom | 2, 81193 | 73 | 71 | 1,697 | 2,862 | 2,224 | 0 |
| Loom | 2, 93193 | 99 | 96 | 1,496 | 2,151 | 1,903 | 0 |

These are ordinary releases. An overlap is one reading with
at least two contributions. The final column counts overlaps
whose measured phase excludes advancing the same phase rate
during moves as during waits. Loom gives a tie. The counts
include repeated measurements of a single signal.
The ends leave 111 unfinished cycles on Spindle and 75 on
Loom. No center moved in the held releases.

A [separate electrical test](ELECTRIC.md) uses the original
noisy closing meter. It can distinguish the contributions
from whole moves and from local rotations in crowded runs.
The single signal is often too weak for that distinction.

## 2b · Emergent consensus universe

Each pair of receivers agrees on the tracks, events and
periods in the table. The [echo apparatus](../unison_tally/meters.py)
compares adjacent returns and the first returns from every
other home. The four bookings lasted 37, 102, 9 and 59
transactions respectively in panel order. Level 1 seed
92192 ended after nine without a complete range survey.
Its records remain in the replay. No paths are scored there.

The first transaction records the opening without a display
mark. Local calibration begins with the first echo at the
second transaction. The counts above include the preparation
and use the order of the records. For a clock between two
full concentrations in the calibrated portion, the signal
spans it spends waiting equal three per Spindle cycle or
two per Loom cycle. A whole move takes one adjacent signal
span with no internal advance. For example, the single
Level 2 release at seed 81193 gives 36 moves and 22 cycles
on Spindle, against 42 moves and 30 cycles on Loom.

On [return to home 95](REUNION.md) a clock calibrated there
reads three spans while nine elapse at home. In the ordinary
Spindle histories 106 of 795 excursions with clean endpoints
have an earlier calibration of the same signal at that home.
The endpoint phase gives a unique duration on 77. Of these,
37 have a positive reading and exclude continuous advance at
the home rate. The same test gives no unique reading on Loom.

This measures a clock on a succession of stops and transfers.
The service supplies the adjacent span. The records do not
establish an independent proper time for free motion,
a third spatial direction, gravity, particle statistics
or an electron mass.

## Replay

The [manifest hashes](manifests.json) give the SHA-256 of
each panel for each hand. Each covers two bookings and
three launches per booking. Each release includes the file
hashes and both receivers' receipts. The [replay](../unison_return_field/replay.py)
runs the Large Defect Collider kernel and checks the Python
repair and reverse comparisons. The new wave runs in Python.
Use a clean [Collider checkout](https://github.com/muellerberndt/large-defect-collider/tree/5e1371f8276a9b01989c3dbc855c178da660f31d)
and an empty output directory. With Python 3.13 and NumPy
2.3.5, set OPENBLAS_NUM_THREADS and OMP_NUM_THREADS to one.
From the repository root, with the two paths in output and
collider, run

```sh
p=model.candidate_laws.unison_duplex
python -B -W error -m "$p.law" "$output" "$collider"
python -B -W error -m "$p.read" "$output"
python -B -W error -m pytest -q model/candidate_laws/unison_duplex
```

The reader marks a different manifest as a different replay
and writes observations.json in each panel. The files retain
the short runs, controls, rounding bounds and meter covariance.
