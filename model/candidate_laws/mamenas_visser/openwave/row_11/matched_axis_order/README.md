# Charged daughter ordering with Cartesian and circular readers

Both simulated stations resolve **2 → 1 → 0** when they herald the calibrated charged circular lines, retain the three face contacts and compare daughters in the same circular frame. The same coherent face and upper circular neutral input give a **cycle** with matched Cartesian parent and daughter readers. This establishes a descending orbital order on the circular instrument. A species assignment would require parent and daughter identities whose measured correspondence survives changes of orbital preparation and reader. All three target masses remained held out. [Design](DESIGN.md) · [Count records](records.json.gz) · [Finite direction implication](../../observer_metrology/electron_roles/DaughterOrder.lean)

## Shared records

The stations use disjoint preparation, calibration and detector draws on the same 240 donor excerpts from USB levels 12 and 13. Each requested-line bank keeps every herald and refusal. Conditional on the observer's rank-one herald, a pooled bank contains 51.8 to 147.2 billion simulated parent admissions per line and setting. The direction frequencies divide by these admissions and include the neutral emission refusals. The terminal banks retain the three contact signs, terminal site and line, and complementary sector outcomes. The neutral input, face contacts and turn rule stay fixed when the two charged analyzers are changed. The labels 0, 1 and 2 are local to each supplied basis. The circular labels follow the earlier orbital clock calibration of the lower circular, axial and upper circular lines. [Held parent records](../heralded_parent_order/README.md) · [Orbital calibration](../../row_09/native_energy_transfer/README.md) · [USB excerpt](../held_daughter_order/sources.json.gz)

| Neutral input and route records | Matched Cartesian readings | Matched circular readings |
| --- | --- | --- |
| Upper circular emission, coherent | 0 → 1 → 2 → 0 | 2 → 1 → 0 |
| Axial control, coherent | 0 → 2 → 1 → 0 | No direction resolved |
| Either input, incoming route recorded before the last comparison | 0 → 2 → 1 → 0 | No direction resolved |

Both adjacent circular arrows with the emitted neutral have positive forward-minus-reverse frequency margins at both levels and both stations. The smallest simultaneous 99% lower bound is 0.0103 percentage points per admitted parent. Those two inequalities give the unique low-to-high circular order **0, 1, 2** by the finite direction theorem. The direct 2 versus 0 comparison is unresolved at the same count budget and is unnecessary for that order. The exact matrix calculation gives a difference of about 0.00109 percentage points for that pair. The route-recorded circular matrix is symmetric to numerical tolerance. Its measured lack of direction agrees with the neutral-independent rotation forecast. [Complete observer instruments](measure.py) · [Balance theorem for recorded routes](../heralded_parent_order/BalancedArrival.lean)

## Transfer between the two readers

With the parent basis held fixed, the stations independently booked the two downstream readers. A separate bank calibrated the probability of each alternate-basis line on every resolved first-basis line. Those probabilities predict the crossed readings if the original line is measured before switching readers and its outcome is discarded. The two calculated versions of that comparison agree, one multiplying the probabilities and the other applying the terminal projectors explicitly.

For the coherent emitted arm, the direct alternate-basis detector differs from that measured-line forecast by at least **1.53 percentage points** in a terminal frequency in both directions of the reader change, at both stations and levels. The bound propagates simultaneous counting uncertainty from the direct and matched rates and the independent overlap calibration. A saved line and calibrated transition probabilities therefore fail to reproduce the direct alternate-basis reading in this instrument. This controls for relabeling the saved line outcomes when interpreting the change in inferred order. [Crossed-basis comparison and calibrated residuals](records.json.gz)

The run is simulated and the charged parent projection and terminal analyzers are supplied. The unresolved species premise is a signed current with independently identified parents and daughters after orbital and route controls.

Read-only replay from the RER root.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.matched_axis_order.measure
~~~
