# When must the fourth reply arrive?

**Loop 15 should receive all four signals together.** Three arrive
at its fifth comparison after the relay launches. The other arrives at
its second. This contradiction uses local order and coincidence.
No calibration of directions, absolute times or lengths enters it.

[Event proof in Lean](Circle.lean) · [Receiver code](read.py) ·
[All signed readings](record.json) · [Checks](test_prediction.py) ·
[Original four-flash proposal](../README.md)

## The observation and its implication

Loop 2, including observer 0, sends one trigger at P. The four
markers receive it at B₁ to B₄. Each immediately sends a marked
reply. The first appearances of these replies on different listeners
give these records. The offsets in each row are read locally, with
the programme referenced to the relay launch comparison. The proof
uses only ties and order **within** rows.

| Loop | 116 | 133 | 135 | 139 | Use |
|---|---:|---:|---:|---:|---|
| 2 | 4 | 4 | 4 | 4 | Joint return Q |
| 18 | 4 | 4 | 4 | 4 | Joint return R |
| 10 | 3 | 4 | 5 | 6 | Distinguishes the emissions |
| 15 | **2** | 5 | 5 | 5 | Prediction from the last three |

Treat each loop as one timelike listener and each first contact as a
future null connection in one regular injective chart conformal to
Minkowski space. This includes the proposed de Sitter patch. Require
the marked trials to identify the same events. The trigger from P
first reaches all four after four comparisons. Send a further mark
at Q. Loop 18 sees it one comparison **after** R. Thus R differs from
Q. Otherwise the null transfer from Q would join timelike separated
reports on loop 18. R differs from P by the future-directed paths.
Likewise the four distinct reports on loop 10 separate the four B
events. A single light cone cannot cross one timelike history twice.

Put P,Q at (−1,0) and (1,0) by a chart translation, boost and choice
of scale. This is a coordinate choice for the inference. Each Bᵢ
is then (0,nᵢ) with |nᵢ| = 1. Write R = (t,r). Direct transmission
to R forces

    2 r·nᵢ = 1 + |r|² − t².

Here r cannot vanish since R differs from both tips. The four nᵢ
therefore lie on a circle. Any three distinct ones span its plane.
The event S where loop 15 receives 133, 135 and 139 satisfies an
equation of the same form on those three points. Being affine in
n, it holds on their whole plane, hence also at 116.
[Circle.lean](Circle.lean) derives that fourth null separation.
The second report of loop 15 is timelike earlier than S. Both
reports cannot be on the future light cone of B₁. A detector blind
to later pulses could not explain the early one under this reading.

## Can loop 15 distinguish the marks?

The [survey](../../light_area/collective/README.md) covers both
incident columns of every active edge before each tested step. The
receipt pins both release manifests and the port digest. The eight
loops use 48 distinct holders. Follow the free c3 response between
commissioned electric launches. Use matched copies to compare with
the same trigger and a parked relay bank. The signed differences are
simulated means on the Level 202 wiring. They include a direct joint
trial, its reverse and a separate check with the extra Q mark omitted.

Each mark is a unit circulation, its reverse or silence. At +2 one
side gives the 116 coefficient divided by 162. Subtract its calibrated
tail at +5. Another side gives the three other coefficients weighted
by 1, 17 and 10, divided by 9,447,840. All 27 possibilities differ.
The code enumerates all 81 four-mark words. The minimum separation
of the raw two-report words in maximum norm is 1/9,447,840. Allow
1/80,000,000 per signed side on each arm, then 1/40,000,000 on the
difference and the same again for the 116 tail. The resulting error
is below half the gap. Single-mark onset checks use separate arms.

This is a retrospective logical test. The prediction function never
receives the 116 arrival at loop 15. The failed hypothesis is that
the group events and the first changes all have the stated null
interpretation. A different direction finder alone cannot fix it.
An optical instrument using other events must qualify those events.
The [one-listener check](../../passing/README.md) gives a separate
experiment on a passing pulse.

## Replay from the RER root

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/aperture_distance/incidence
m=model.candidate_laws.reciprocal_seam.openwave.row_28.aperture_distance.incidence
python3 -B -m "$m.read" | diff - "$d/record.json"
python3 -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Circle.lean")
~~~

Pass the release observations directory to the reader with `--mounted`
to replay from both archives.
