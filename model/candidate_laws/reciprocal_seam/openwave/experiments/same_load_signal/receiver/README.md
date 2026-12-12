# Can another pair read the phase without a message from the sender?

**Yes, with two controlled round trips.** Observers 44 and 48 return
their charge home before the wait. Observers 4 and 8 interrogate their
own charge. They can distinguish opposite input phases without learning
anything from a sender report. A second comparison using three starting
times rules out an apparatus which measures the input and prepares a
replacement from the result. Both statements concern **a signal in the
radiative field**. All material stocks return to their original owners.

[Design and exploratory choices](DESIGN.md) · [Finite implication](PROOF.md) ·
[Scheduled copies and counts](banks.json) · [Exact count check](certificate.py) ·
[Lean inequality](Receiver.lean) · [Separate seam calculation](test_receiver.py)

## How to tell

Place a charge of −3 thirds at 44, one of +1 at 4, two more +1 references
at 0 and 1, and leave the other owners empty. Use the calibrated gradient
and the transverse ground. The input is a two-level **controller** at
44. Its two settings say “exchange with 48 and exchange back” or “wait
twice”. Perform that controlled operation, mix the two control levels
with a Hadamard, and perform the same controlled operation again.
Every swap takes one comparison including its field step. Release after
four comparisons. Leave the controller unread and the emitter quiet.

On its own continuing clock, 4 waits a specified number of comparisons
from release. Its probe compares staying home with exchanging with 8
and returning. The relative phase at its analyzer chooses which of two
binary signs it reads. No run is rejected. Matched copies give the
following imaginary-quadrature means, calculated before sampling.

| Wait at 4 | Input X+ | Input X− | If the source loses the phase |
|---:|---:|---:|---:|
| 0 | .000020431 | .000020431 | .000020431 |
| 1 | .000060778 | .000052297 | .000056538 |
| 43 | −.001885836 | .001010064 | −.000437886 |

The **difference** vanishes at immediate start. At one extra wait the
part of the analyzer phase due to the second round trip is exactly
2/232551 radians, giving a sign contrast of 0.000008481. The probe
itself occupies two further comparisons. At 43 the sign contrast is
about 0.00290. Leaving out the second round trip or copying the first
route into an uncontrolled record loses the contrast. The minimum
enrolled separation of the two pairs is ten contacts. A merged face
can span several contacts. These counts give no propagation speed in
metres per second.

A classical device can also send a phase-dependent sign. For a stronger
test give 4 four choices, idle or starts at 43, 44 and 45. Compare each
pair of choices coherently on fresh copies, with six independent input
preparations. The [score](PROOF.md) must be nonnegative for every
measurement followed by preparation from its classical result. Here it
is **−0.0000015504**, with a simultaneous 99% upper bound below
**−0.00000071**. This small margin calls for very large simulated banks
and tight calibration. The test trusts the six preparations, a common
phase reference and the receiver circuits. It establishes neither
perfect recovery of an arbitrary input nor a device-independent test.

## All disjoint six-owner circuits

We also used the [two-way winding apparatus](../../../row_04/quantum_flight/README.md)
on every ordered pair of simple hexagons with no common owner in the same
complete Level 1 chart. The two sender settings now wind in opposite
directions. Each receiver appointment winds in the forward direction.
These loops take 70 records each. Start on the least address on each rim.

* Idle and two consecutive starts in 0 through 127 suffice for a negative
  calculated score in **87 of 94** directions. The seven exceptions are
  rims 9→19, 16→7, 19→5, 19→25, 22→24, 24→22 and 25→19.
* Idle and three consecutive starts suffice in **all 94** directions.
  The largest upper limit from the 94 count banks is −0.00017444.
  This uses a selected appointment for each direction. Only 7,602 of
  11,844 tested four-choice schedules give a negative calculated score.
* On rims 23→4, starting owners 44 and 4, even the nearest rim owners are
  eight contacts apart. Starts 44, 45 and 46 give a score of −0.003557.
  The proposed immediate-start null **fails for this long apparatus**.
  Its first probe already distinguishes the phases by 0.04103 in its
  imaginary sign. Radiation can propagate during the 140 source records
  and the 70 receiver records. The shorter round trips above test the
  onset directly.

## Which claim changes?

The [earlier location test](../README.md) holds two distinct material
words through release. With the sender unread those words eliminate
every phase comparison at the receiver, even with the same field step.
The controller here mixes the route labels between two writes.
Interference can then survive discarding the emitter. This is a new
preparation with supplied coherent operations. It identifies a
phase-sensitive release that other owners can test locally. It does
not give free transport of the original charged pair, a particle count,
a rest mass, or a new assessment of OW-04, OW-23 or OW-29.
The [one-quantum persistence study](../../../row_04/quantum_flight/README.md)
remains a different preparation and detector. No Level 202 observation
is inferred.

## Reproduce

Release `20261203-electric-seams-v1`, Level 1 seed 2026120113.
The mounted manifest SHA-256 is
`af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.
Run index SHA-256
`dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`.
The 80 owners, 105 seams and 27 faces use this extract. The continuing
clocks, charges and detector records are commissioned simulated replays.
The archive itself contains no such sign banks.

From RER with NumPy, NetworkX, SciPy and pytest, run the commands below.
The first uses the standard library only. Add `--archive-only` to the
second command to skip the mounted comparison.

```sh
d=model/candidate_laws/reciprocal_seam/openwave/experiments/same_load_signal/receiver
python3 -B "$d/certificate.py"
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.experiments.same_load_signal.receiver.measure
python3 -B -m pytest --import-mode=importlib -o consider_namespace_packages=true "$d"
cd Lean
lake env lean -DwarningAsError=true ../"$d"/Receiver.lean
```
