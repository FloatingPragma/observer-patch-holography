# Opposite upper-line arrivals on one signed receiver clock

The two ranged paths deliver orthogonal circular rays to each of three common pickup ports. Both read the same upper gap when each uses its own vacuum. On a single fixed native receiver clock their signed phases separate by at least 1.70418 radians per reference turn at simultaneous 99% coverage. One ray is the fixed receiver's ground line. A supplied common clock makes both lines degenerate and confirms the detector can resolve that case. [Replay](__main__.py) · [Observer records](receipt.json.gz) · [Finite clock implication](CommonClock.lean)

## Route both upper lines to the same pickup

Use the six held paths from 7,961,446 and 7,961,969 through 7,961,444 to the three pickups at row 7,961,449. At all sixteen held openings herald the donor in its upper clock line and the other ports in their calibrated ground. Take the same retained positive emissions, gateway comparisons and cold cuts as in the ranged lower-line experiment. The executable verifies the native positive operation on the upper material at every contact. Keeping the final pickup and heralding all other ports cold has exact probability 1/4096 per complete preparation. The replay checks 29,760 original comparison bits and 2,880 terminal bits. [Ranged paths and archived preparations](../ranged_optical_steps/README.md) · [Lower-line common pickup comparison](../cold_optical_carrier_phase/README.md)

Compare the received line from each path in the same receiver chart. Both are perpendicular to their common real axial direction. Their projections distinguish the two circular rays at the same physical pickup, with each path's upper ray equal to the other path's ground ray up to phase. The two simulated banks record 945,176 matching-ray hits and 945,814 opposite-ray exclusions, with zero mismatches in those comparisons. The nominated geometric direction is the independently reconstructed center chord of the arrival gateway. Its longitudinal probability is 0.36987656 for both circular preparations, with a simultaneous lower bound of 0.35416. [Independent chord construction](../../../../row_29/emitted_plane/measure.py)

## Hold the turn and reference fixed while changing the source

At each cold upper arrival, use a coherent flag to compare a native local clock turn applied to the collected upper ray with the turn applied to an independently calibrated reference. The real and imaginary flag measurements read the signed phase difference, with the cold arrivals, terminal counts and refusals retained. The flag is the measuring apparatus. The compared turn on the receiver is the registered native turn.

With each route's own ground and signed receiver turn the read gives about 1.76087 radians per reference turn for both. At the same pickup, fix one native receiver turn on its clear 0–1 reference seam and use the shared axial reference for both arrivals. The two signed phases are approximately $+0.88044$ and $-0.88044$ per turn. The simultaneous intervals lie within [0.84836, 0.91225] and [−0.90926, −0.85541] respectively. Changing from the axial reference to that native clock's ground adds the same offset to both. The two ground-relative gaps are then zero and 1.76087 radians per reference turn. This uses the same received rays under one clock and one vacuum. [Finite signed difference](CommonClock.lean)

As a sensitivity control, supply a clock with the axial ray fixed and an equal phase advance on both collected circular rays. Both source routes then read the same positive gap on the common reference using the same flag. The supplied clock changes the measured generator while keeping the receiver stock and cold-arrival selection. It leaves the geometric polarization read unchanged.

The two route-specific upper labels thus give independent orbital polarization directions and a split fixed-clock read. Those directions have longitudinal weight on the common gateway chord. Their existence does not discharge the common-frequency transverse premise on the received mode. The finite photon comparison additionally requires the same mode's physical momentum and frequency identification. [Finite light-signal premises](../../../../../../../../Lean/Screen/LightSignalMaxwellComposition.lean)

Run from the research root.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.boson_search.common_clock_upper_pickup
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/boson_search/common_clock_upper_pickup/CommonClock.lean)
```
