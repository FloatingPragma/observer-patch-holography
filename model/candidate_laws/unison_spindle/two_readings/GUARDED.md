# Can a measured transfer masquerade as an electric response?

**2a · Retrospective control.** Unison Spindle
with matched Loom, observer homes 0 and 319 on settled Level 2
spheres. The final law has not been found. Follow-up to the
[allocation measurement](ALLOCATION.md).

The primary instrument adds a known gain to the opening minus
closing. Here the gain never enters the electric outcome. Discard
every edge where any selected assignment can change the next
transfer. Use the same rule for all measured contacts and both
arms. This is a calculation on records already delivered.

[Calculation](guarded.py) · [Scores and preparation hashes](guarded.json) ·
[Transfer check](test_guarded.py)

The original pairs of manifests are also in
[the reunion comparison](https://github.com/FloatingPragma/observer-patch-holography/tree/de2fed2fe5de636783777d233dd14f7eb802ed0c/model/candidate_laws/unison_spindle/reunion_clocks)
and [the surface measurements](https://github.com/FloatingPragma/observer-patch-holography/tree/de2fed2fe5de636783777d233dd14f7eb802ed0c/model/candidate_laws/unison_spindle/surface_memory).
Use only the six named unpulsed panels. The nominal archive
locations and entire preparation sequences are in the [measurement file](guarded.json).
The 800 starts are disjoint from the 288 that informed the design
and the 384 primary starts. Their other readings have been studied.
Earlier starts use the same standalone Collider revision and
the same readout. Verify the pinned manifests, the two complete
deliveries, the settlements and the field equality in every pair.
Count the field once.

## What the electric outcome uses

Take t from 8 through the penultimate active report. Use the
same odd-total selections and disjoint circuits as the primary
experiment. Mark both ends of all selected contacts. Visit the
contacts of report t+1 in the delivered order at each home.
If an appointment touches a marked home, discard its edge
and mark both homes. An induction on the local orders proves
that every surviving transfer has identical inputs for every
assignment of the selected coins, holding the new comparisons
fixed. Discard all appointments last for both homes as well.
This keeps the next selected signs out of the outcome.
Unselected comparison differences are independent of current
choices. Apply a separate mask for the even-total control.

For each remaining edge of the two circuits measure half the
sum of the closing at t and the opening average at t+1, minus
the closing at t+1. Multiply by the selecting sign, by the
circuit sign at the source, and by the traversal sign of the
reading. Add the terms for both circuits. The prediction uses
the same real-trace P for each circuit as before, multiplied
by twice its number of retained edges divided by circuit size.
The current gain, the reporting offset and the forces from all
other circuits contribute zero in the sign average. No retained
edge receives a change of load from a selected coin before this
comparison. The response is still a surface field effect on
incident circuits.

The earlier control uses opening average minus closing at t.
The conditional sign argument from the primary comparison
still applies. In particular the closing at t was taken from
an edge other than the selected contact. A previously observed
error in it is a fixed offset multiplied by a new fair sign.
At t+1 no final-pair coin can act on the retained edges and
the average of the two opening measurements is independent
of their difference. Unknown future transfers and the choice
of when to stop therefore supply no answer to the sign test.
No independence between the controls is required.

## 2a · What can the receivers resolve?

Of 150,923 odd choices, 149,287 have usable meters, giving
650,388 electric contributions. Keep zero rows for all the
others. The observed signed sum is 17,000.079 and the predicted
sum 16,704.569. The ratio is 1.018. The surviving common slope
is bounded outward by 0.536 and 1.500. The score for slope zero
is 43.415 and that for one is −23.413. At the same zero slope
the earlier control scores −21.460 and the even control −3.292
(995,553 usable of 1,008,673). Reject only at or above log(2000).
Use the primary sign argument with rates 0.004 for the odd
measurements and 0.001 for the even control. The three
allowances total 0.003. Unknown slopes that vary across
settings need a separate comparison.

## 2b · Scope

This supports a local response outside the routes of possible
load transfers. It gives no evidence that the measured
electromagnetic analogue is gravitation. An actual proper time,
a shared third dimension, particle identity and rest energy
remain separate questions.

## Reproduction

Use the [primary environment](README.md#replay). Set ROOT to
the parent of the six archive folders in the measurement file.
To rebuild them use an empty directory and add
`--generate "$LDC"` with the same standalone Collider revision.
The reader compares the scores to the saved observations.

~~~sh
python -B -m model.candidate_laws.unison_spindle.two_readings.guarded "$ROOT"
~~~
