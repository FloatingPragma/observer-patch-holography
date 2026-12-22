# Does going back restore the transported material?

The mark returned to its starting port, and both simulated stations recorded changed polarization probabilities. This held on both work-writing pins and all eight level‑13 arrivals after two hops. Three laps of the first eligible triangle also changed the readings on both pins and all five archive pairs with two recorded clear neighbours. Switching to the independently calibrated inverse pulse restored the readings within counting uncertainty. [Protocol](DESIGN.md) · [Complete count banks](records.json.gz) · [Independent count decoder](verify.py)

| Route compared with the parked material | Work-writing pins | Level‑13 arrivals |
| --- | ---: | ---: |
| Out and back on the same booked seam | 2.00 points | 33.28 points |
| Out and back with the generator labels reversed on return | 4.40 points | 42.05 points |
| Forward triangle followed by the reversed triangle | 3.74 points | 22.68 points |
| Three forward triangles | 5.72 points | 23.78 points |

Each number is a simultaneous 99% lower bound in **percentage points**. For each station, source and gateway sign, the decoder takes the strongest difference among the fixed detector bins. The table gives the smallest such bound in the listed cohort. Both gateway signs enter separately. The largest upper bound on any change in the writer controls is 0.59 points. The level‑13 inverse and positive-sign controls give an upper bound of 0.184 points. The matched-posting vacancy is included in the writer controls. [Count reduction](verify.py)

## Shared records

The source is the same mark that crossed the previous gateway. The writer receipt joins each arrival to its coded-odd work record. The My Passport byte ranges supply the two original sweeps on both sides of the gateway. All eight archive pairs had a recorded clear neighbour for the two-hop return. Five had a face with two recorded clear neighbours. Face eligibility depends on the archived sector words and carrier labels. [Prior gateway assay and source provenance](../transported_phase/README.md)

Each station counts local appointments and keeps the signs and both sector outcomes of each attempted contact. A route proceeds only on the chosen sign together with a mark transfer. Each completed station reads the same Cartesian bins and three linear polarization settings as its parked comparison. The independent decoder keeps every original start, including failed commissioning, stays, and failed attempts during the route. It checks the one-in-four selected contact probability within its simultaneous counting and rounding bounds. All banks are simulated draws from the specified finite instruments. The route uses the retained comparison and its public sector readings. [Acquisition](measure.py)

## Finite implication

An inverse-compatible assignment sends a reversed edge to the inverse of its forward operation. Composing the two then fixes the probabilities of every terminal read at home. A transport of cubic order also fixes those probabilities after three laps, including when its net action is a scalar phase. The measured changes contradict those consequences for the tested booked routes. Reversing the generator labels on return leaves a resolved change. Recharting the endpoints conjugates the round-trip operator at home and cannot turn this measured change into an identity. [Finite path reversal and cyclic-sector implications](../../../../../../Lean/Screen/HolonomyInterference.lean)

The inverse control uses the pulse with antipodal port labels in opposite order. Under the registered triplet law, negating both port vectors reverses the sum term, and interchanging their order then reverses the commutator term. That pulse is the exact adjoint at the same contrast. Substituting it for the returning pulse leaves the physical route and terminal detector fixed. Both stations observe the corresponding return in the two-hop and face controls. This closes the material-return comparison on the declared inverse control. A source-generated cyclic-sector transport needs a different construction and an independent test on that construction. The measured binary link work retains its original scope. [Coded-odd work on the same source](../transported_fusion/README.md)

## Replay

From the RER root, regenerate the full detector banks or decode the saved counts without the instrument implementation.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.closed_route.measure
python3 -I -B model/candidate_laws/mamenas_visser/openwave/row_22/closed_route/verify.py
~~~

To verify the original byte ranges, add the following option to the acquisition command.

~~~sh
--archive '/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129'
~~~
