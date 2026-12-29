# Which flight did the observer time?

**Observer 32670726 can tell which of two inputs was missing
at a distant junction.** In the two controls its complete
list of payments is identical. With a native report from X, its
first receipt carries credit 2 in one control and zero in the
other. X is the contact where the optical deposit can be caught.
A report from the junction alone gives 2 in both.

This is a measurement on [level-indexed repair v0.1](../../../SPEC.md)
with prepared instruments on two bounded Level 202 charts. The
final law remains open. The timing tests below compare local
readings. A physical clock rate and electron mass remain open.

## 2a · Start both arms before the return

Use the [optical preparation](../../particle_identification/joint/pair_line/return_scan/README.md)
in either source sense. At clearance give J (32676876) two
units together. One pays a reference. Start the science guide
directly or after an exchange with X (32676889). The
[earlier comparison](../../particle_identification/joint/pair_line/return_scan/speed/README.md)
started its reference after the exchange. Now the reference
is already travelling when X replies.

At the common receiver T (32670726) reverse the local inlet priority on
a copy. A tie means the first payer changes. T can score the
race from its own book and its inlet chart. The audit checks
both ends of every payment. Number the added round trips on
the science and reference arms m and n. With direct launch
the tie is at m = n+1, with the X return at m = n. Smaller m
gives science first and larger m gives reference first.

Both settings gave the predicted order on all 25 prefix pairs
and 21 further placements in each source sense. Removing
a resident at any selected side station stopped its branch.
Diverting the optical deposit stopped the return at X. The
[three-trip comparison](CONTRAST.md) subtracts off a fixed
launch delay. The [longer comparison](RESOLUTION.md) tests
how much the order alone can tell us about elapsed times.

## 1 · What information survives the junction?

On a diverted copy replace the missing payment with one grant
at J just after X receives. On all 50 prefix comparisons across
the two senses, at either priority, every post-launch word
outside J and X matches the genuine return. That includes all
eight side stations, T and the final disposal. The grant,
earlier optical records and J and X distinguish the controls.

Here is why a longer passive guide alone cannot help. In both
cases J has paid C and X and now faces B. The reply or the
replacement leaves one surplus for the same next departure.
The other arm has received the same input. Start the two
downstream copies with equal hands, stocks, messages and
priorities, including any marks they read. If every subsequent
input across the cut matches, each payment sees the same
local data and gives the same output by induction. Here the
ordinary payment words match and no route returns upstream.
A report from across the cut can violate that hypothesis.

The [adaptive source test](../../particle_identification/families/face_returns/bounded_charge/unforced/returns/remote_probe/origin/adaptive/README.md)
at 3048 has a stronger equivalence. There the working records
already agree at the cut, including the delivered dates.
Choosing later challenges by their outcomes cannot recover
the lost origin. Here J and X keep different records, so
the question is whether a receiver can get the difference.
The radar controls below address missing inputs. They do
not identify an original unit after an exact replacement.

[Launch plan](PLAN.md) · [Books](races.json.gz) · [Reader](read.py)

## 2b · Compare the turnaround and return on the same release

Use the [radar experiment](../../particle_identification/joint/pair_line/return_scan/speed/radar/README.md)
with a second arm through B (32670739). Now T, called W on
radar, launches both arms. At B the first receipt comes from
K. Compare the next arrival from J or the marker inlet U.
B's first two onward payments use K and U. At W compare the
first returning inlet M or H. Cross the two priority reversals
independently. A reply can affect later receipts.

All 27 settings per source sense gave both predicted orders.
At the two settings below both B and W see ties. Shortening
the ten-contact science guide by two gives M first. Lengthening
by two gives H first. Both changes leave the B tie intact.

| J before B | Extra marker trips | W reads B | W reads X | W reads C | B reads J on J's payment |
| --- | ---: | ---: | ---: | ---: | ---: |
| X | 0 | 3 | 2 | 0 | 2 |
| C then X | 1 | 3 | 2 | 1 | 3 |
| X diverted, either setting | as above | 2 | 0 | 0 | No payment |
| Marker stopped, X | 0 | 2 | 2 | 0 | 2 |
| Marker stopped, C then X | 1 | 2 | 2 | 1 | 3 |

Read the W columns at its first receipt. C is 32676879.
Each column uses a separate placement of the two native
listeners. All four placements reproduce every original
payment. The independent reader follows the ordinal of each
directed payment back through the books and recovers every
reported date in both directions. The original optical
receipt at X counts, including before the pilot reaches X.

At fixed priorities both double ties give identical compact
books at B and W through settlement. With either input missing
W sees M first and its whole compact book is again identical
across those controls. Yet B's first onward payment has a
different cause. The records support propagation of reports
through B. They do not assign an individual projectile to
one of two departures when both reports can reach both.

Count distinguishable histories among the six preparations
at fixed priority and sense. Include all local words and
reports through clearance. Pooling two histories is an audit
comparison. A party unable to receive the other's last
record cannot claim that joint reading locally.

| Pair | First alone | Second alone | Pooled |
| --- | ---: | ---: | ---: |
| W, B | 2 | 3 | 3 |
| W, X | 3 | 2 | 3 |
| W, C | 4 | 4 | 6 |
| J, B | 4 | 5 | 6 |

In a stationary timing model let d be the difference of the
two arrival dates at B, science minus marker. Let e be the
corresponding difference at W, with k converting B intervals
to W units. With the same assignment of the two continuations,
the difference of their durations is e − kd. Clock origins
cancel. If each tie bounds the absolute difference by ε at
its station, the residual is at most ε_W + k ε_B. Changing
the turnaround between the two ties bounds the change in
science duration by twice this bound plus any marker drift.
The exchange identifies which readings enter this comparison.
It does not calibrate k, the assignment or either error.
The [caller test](../../particle_identification/joint/pair_line/return_scan/speed/caller_clock/README.md)
already rules out one fixed ratio of receipt periods for
J and W on its direct and reflected trials.

[Two-clock plan](TWO_CLOCKS.md) · [Orders](duo.json.gz) ·
[Report predictions](WITNESS_PLAN.md) · [Reports](reports.json.gz)

## Reproduction

Run the four readers here with standard Python. The native
acquisitions use the candidate's NumPy and C environment.
They regenerate the original optical books before each launch
and check the saved suffixes to clearance. Width 9 reverses
independent traversal. Compare physical payments on the two
widths using each chart's inlet order. The [extended experiment](RESOLUTION.md)
retains both encodings. Each radar shot except the stopped marker has one
final payment from 33358354 to the physical collector 33358365.
The collector has no receiving book. No other unpaired payment
is accepted.

```sh
python3 -IBS read.py
python3 -IBS joint.py
python3 -IBS reports.py
python3 -IBS resolution.py
python3 -IB acquire.py
python3 -IB duo.py
python3 -IB witness.py
python3 -IB extend.py
```
