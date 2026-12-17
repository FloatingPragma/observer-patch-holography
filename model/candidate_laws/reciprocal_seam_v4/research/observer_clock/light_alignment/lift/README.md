# Can screen directions predict a sign on the paid charge?

**Two groups of receivers predict different interference
rates at the two charged contacts.** Each group uses only
its own electric pulse comparisons to set the directions.
A label that changes basis only at the visited sites
would miss both signals. A phase from the field can
imitate the first experiment. Reversing the operations
in a second experiment removes that explanation for
central phases.

This is a proposed transport on the [two-state
extension](../joint_price/TURNS.md). It couples the
label to three directions recovered from the screen.
The rotation rule and the two-state carrier are supplied.
Neither a physical spin assignment nor a free electron
mass follows from this experiment.

[Design and exploratory result](PLAN.md) · [Rotation proof](PROOF.md) ·
[Circuits](paths.py) · [Pulse predictions](pilot.py) ·
[Interference](turn.py) · [Tests](test_lift.py) · [Scalar checks](Lift.lean)

## Which observer makes the prediction?

Use the Level 4 chart of `20261203-electric-seams-v1`,
seed 2026120113, manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
Use the [paid pair](../joint_price/README.md) with charge
−3 at 1207 and +3 at 1197 in thirds, and the same
electric connector through 1205 and 1194. Activate only
one contact on each preparation. Its tip is 1204 or
1189 respectively. Leave the other charge at its root.
Use the lowest active line without a position mark.

One bank has receivers at 1207 and 1204. The other
has receivers at 1197 and 1189. For calibration issue
[free pulses](../bearings/CLOCK.md) on the links of the
tested circuits. Retain every continuing appointment
on each receiver's matched clock. Each bank uses the
three slow components of the response at its own
ports to reconstruct a line for every tested link.
Rotating or reflecting the whole reconstruction leaves
the prediction unchanged. The replay compares the two
calculations with the full signed survey.

For each contact take the two response nodes incident
on its link in the [reconstructed graph](../bearings/README.md).
Their ports give two six-step circuits A and B. Orient
A to start at the root and traverse the charged link
first. B traverses it last, backwards. The observer at
the root can describe both circuits by the following
successive holders, with a final return to the start.

| Root | A | B |
| --- | --- | --- |
| 1207 | 1207, 1204, 1172, 1175, 1173, 1206 | 1207, 1205, 1194, 1195, 1192, 1204 |
| 1197 | 1197, 1189, 1191, 1190, 1196, 1199 | 1197, 1194, 1205, 1213, 1210, 1189 |

## Which comparison removes a field phase?

Use a balanced control. On one arm follow A, B,
A backwards, B backwards. Call this operation C.
On the other arm wait with the same free terms suspended.
Return all route records coherently and measure the
difference port. The first experiment repeats C.
Even a pure field displacement can give a scalar phase
on such a sequence, as in the [electric control](../joint_price/TURNS.md).

In the second experiment follow C, A, C backwards,
A backwards. Now a scalar C cancels. Use the same
apparatus for each repetition. Choose the integer
nearest the first predicted phase reversal at 1207.
Use this number unchanged at 1197. Also report the
separate choice from the local rotation at 1197.

| Sequence | Root | Repetitions | Two-state difference probability | Unpolarized vector probability |
| --- | ---: | ---: | ---: | ---: |
| First | 1207 | 21 | .9984–1 | 0–.0035 |
| First | 1197 | 21 | .9921–.9942 | .0161–.0203 |
| Second | 1207 | 11 | .9984–1 | 0–.0032 |
| Second | 1197 | 11 | .8143–.8170 | .3983–.4037 |
| Second with local setting | 1197 | 15 | .9970–1 | 0–.0067 |

The near reversal at eleven repetitions fails to
transfer. Both pulse banks predict .815638 at 1197.
The independent complex exchange calculation agrees.
This is a prediction for simulated instruments under
the declared coupling. No Collider detector or physical
spin analyzer was run. A label with site frames alone
gives zero throughout. A memory implementing the same
noncommuting link operations stays tied.

The table covers the [direction errors](PROOF.md).
For eight frequency tests covering both settings,
sequences and contacts, 2¹⁴ independent accepted
preparations each would give a simultaneous 99% count
radius below .0151 by Hoeffding's inequality. This is
a budget for a future sample. It presumes coherent
control, reproducible pulses and no selection by the
result. The rotation rule leaves the two-site activation
price intact. It requires a separate interference
experiment because the price alone cannot detect it.

## Replay

From the repository root in a POSIX shell

```sh
m=model.candidate_laws.reciprocal_seam_v4.research.observer_clock.light_alignment.lift
python -B -m "$m.pilot"
python -B -m "$m.turn"
python -B -W error -m pytest -q -p no:cacheprovider --pyargs "$m"
```
