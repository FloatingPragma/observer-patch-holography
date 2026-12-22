# Does mobile screening preserve the work of separating the same fixed pair?

Two simulated stations compared fixed parity charges on the previously commissioned 20-cell, 30-gateway workbench. With no mobile pair present, a cold receiver bank recovers exactly one extra exchange unit per gateway between the pins. With one additional pair admitted and allowed to move in the interior, the antipodal excess after 128 freely chosen appointments was **0.01951 and 0.02014 units per gateway**. Each station's simultaneous 99% upper bound is below **0.058**. Every length from zero through five was measured. This is a finite-time response to a specified mobile population. The effect is identifiable without steering either mobile charge toward either fixed endpoint. [Joint receiver records](records.bin.gz) · [Results by distance, time and station](results.json)

## Preparation and record

Use the two original enrolled parity charges, with their source slots held at cell 0 and the end of the original shortest route. At distance zero the pair is reunited. Preparing the route writes one odd sign on each traversed link. Each pin has a known material slot distinct from the mobile inventory. Only the endpoint occupations and their addresses are relevant: the two mobile labels may be exchanged throughout without changing any finding. Identity here is the enrolled binary charge readable by the six-visit writer and like-charge fusion test. [Pinned source and receiver registration](../flux_work/REALIZATION.md) · [Native charge and energy checks](../flux_work/PROOF.md)

Admit one additional neutral-total pair on the endpoints of a uniformly selected gateway, with that first gateway carrying its sign. At every appointment choose one of the two mobile carriers and one of its three incident gateways uniformly. If its destination already contains the other mobile carrier, retain both positions and the field unchanged. Otherwise make the compiled sharp crossing, including its source-specific charged/neutral writer and sign census. Every clock count is a proposal, including blocked proposals. The random calendar has no access to the pin addresses, link energy, or terminal outcomes. Fixed source registers remain parked. This protocol counts completed service opportunities in the enrolled bench, without assigning physical seconds to a gateway or simulating the entire original microscopic relocation latency. Its permitted occupancy and staging of the fixed and mobile sources are apparatus inputs. [Underlying gateway routing](../flux_work/geometry.py)

At 0, 8, 32 and 128 appointments, the endpoint reader gives the two mobile addresses. A complete field-to-cold-bank swap returns the odd-link word on the 30 receiver bonds. The two charges screen both fixed pins when one occupies each pin and the local charge parity cancels at both. The receiver can still retain a closed loop. Each original start retains both mobile addresses and six receiver words, one for each distance on matched-calendar replicas. The first word is the coincident-pin background. This is a finite code-level simulation of the previously verified charge writer and conservative receiver exchange. It uses analytic marginalization of their elementary bookings. The supplied stationary pins are known by preparation; the terminal parity-divergence census crosschecks their positions jointly with the mobile records.

## Observed distinctions

The slope below is the antipodal excess work above the same mobile background, divided by five gateways. No extrapolation or fit enters it. All individual distance increments are reported separately in the results.

| Mobile appointments | Station A | Station B | Independent finite prediction |
|---|---:|---:|---:|
| 0 | 0.93440 | 0.93298 | 0.93333 |
| 8 | 0.70911 | 0.71519 | 0.71261 |
| 32 | 0.34548 | 0.34873 | 0.35037 |
| 128 | 0.01951 | 0.02014 | 0.02048 |

Each entry in the station columns has simultaneous counting half-width 0.03743, rounded upwards. The extra calibration allowance described below is below 0.00001. Parking the writer after the initial adjacent pair is prepared keeps the time-zero slope at every stop on the same mobile calendar. With no additional charged material admitted, the identical gateway appointments use the measured neutral/neutral channel. For either incoming sign that channel retains it with probability one on the enrolled code. Induction on the actual tape therefore gives the original pin word at every stop, exactly zero additional charged endpoints and exactly distance d units recoverable. Both neutral input sign calibrations at each station are checked during replay. This addresses spontaneous pair creation only on this declared neutral service.

At five gateways after 128 appointments, both pins were locally screened on 87 and 91 of 16,384 starts. The simultaneous upper frequency bounds are 0.816% and 0.846%, including calibration allowance. Among these screened starts, 87 and 90 still delivered positive work. The mean full work on the pinned specimens was 14.77478 and 14.77344 units. The small *excess* reflects randomization of link work in the mobile background as well as the measured incidence of local screening. Treating the small slope as a high rate of endpoint cancellation would contradict the joint records.

## Finite comparison and uncertainty

Write the baseline auxiliary trail as B and the measured initial pin-route word as P. Every admitted crossing flips the same traversed bit on matched replicas. Calibration and the preserved pin enrollment therefore give receiver words B and B XOR P. Summing their work difference yields a contribution +1 for each route bond that was even in B and −1 for each already odd. At all stops the independent evolution over the 380 ordered positions propagates ordinary address probabilities and one signed parity weight per bond. For a proposed crossing it moves the address weight and reverses just that bond's signed weight. A blocked proposal is the identity. Summing the signed weights over the pin route predicts the excess. The count-only test reads every original receiver word, independently checks its divergence and recovers the screening and work summaries. [Producer](measure.py) · [Independent checks](test_screening.py)

Each station has 16,384 independent original starts. Times, distances and matched replicas within each start may be correlated. For distance d the range of the paired work contrast is 2d. For adjacent distances it is twice the size of the symmetric difference of the chosen routes. A shared Bonferroni budget of 240 comparisons gives the reported Hoeffding radii and two-sided exact binomial screening intervals at family error at most 0.005. A second family error of 0.005 bounds the elementary false-sign and failed-exchange probability from the historical all-success calibrations (including a numerical allowance). The worst tested route reads at most 30 receiver exchanges and uses at most 134 writes per specimen. A union bound covers both specimens in a contrast. Allowing a worst-case change of 60 work units per contaminated pair contributes below 0.00001 units at any tested distance. All uncertainty is conditional on the ideal routing, service schedule and calibrated detector construction.

The admitted pair is a supplied source; its subsequent motion is autonomous under this calendar. Ordinary uncommissioned material may admit different charged populations or other colour dynamics. These observations constrain a finite-time parity-field work contrast. Equilibrium string breaking, a static potential for fundamental SU(3) colour, and transfer to GeV/fm require separate evidence. **OW-22 remains Partial.**

## Replay

From the RER root run:

~~~sh
.venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.row_22.mobile_screening.measure
.venv/bin/python -B -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_22/mobile_screening
~~~

The replay validates the two historical calibration banks and compares both output files. The raw gzip contains records in station, stop and original-start order. Each little-endian record is two unsigned address bytes followed by six 32-bit receiver words in distance order. Bit positions use the sorted gateway list in the source geometry.
