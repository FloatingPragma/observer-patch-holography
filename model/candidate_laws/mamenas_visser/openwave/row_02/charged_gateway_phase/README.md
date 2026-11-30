# A neighbouring owner reads the phase on the arriving charge

Two simulated stations recover the sign of the launch phase from the arriving charged orbital on **201 archived routes** crossing a real gateway at sphere levels 12 and 13. The charge takes **two to five contacts** to reach the far owner. Observers record the marked location and the comparison sign at every contact. They never read or replace the travelling orbital between contacts. Hiding the first sign erases the phase distinction at the receiver even if every later sign remains. All sign and position probabilities are equal for the two launch phases on the measured route. [Design](DESIGN.md) · [Complete count records](records.json.gz)

The observers use the same first phase-sensitive comparison as the earlier one-contact run. A first arrival can continue along a shortest route to an eligible clear gateway peer. Of the 240 donors, 39 had no such peer under the declared route selection and are kept as protocol refusals. The 201 admitted routes include 21 spanning two contacts, 93 spanning three, 80 spanning four and 7 spanning five. The selected peer is the actual archived clear stock, with its reciprocal endpoint and both recorded sweeps retained. [Raw gateway excerpts](gateway_sources.json.gz) · [USB held donors](../../row_11/held_daughter_order/README.md) · [Earlier phase calibration](../charged_phase_transfer/README.md)

| Shared comparison | Reading |
| --- | --- |
| Opposite signs resolved by both receivers | 201 of 201 eligible routes |
| Smallest simultaneous 99% lower bound on either signed mean magnitude, given far arrival | 0.00907 |
| Largest observed difference in far arrival frequencies between phases | 0.000182 per original start |
| Initial location recorded | No resolved orbital phase contrast |
| Registered fresh comparison and delivery at the gateway | Zero far arrivals |

The counts are independent seeded simulated records with $2^{26}$ original starts per phase, arm and eligible route at each station. First-site refusals and failed handoffs remain in the counts. The phase mean uses only far-shared arrivals and applies the recorded first sign to the circular detector score. The actual arrival denominators set the simultaneous 99% intervals. Earlier independent ray calibration predicts the conditional means through the square root of the measured perpendicular weight. The old and new interval events together have at least 98% coverage by the union bound. [Acquisition and record checks](measure.py)

## The finite implication on the same records

At the first neighbour the two launch phases give the orbital proportional to $u+s_1e^{i\phi}v$, where $s_1$ is the public first sign. For each subsequent comparison the marked and clear sector records are sharp and opposite. On arrival, its signed comparison takes the actual marked orbital through the booked local rotation and multiplies its unnormalized amplitude by the comparison sign divided by two. The sign is global on that branch. Summing the two signs gives one-half throughput at each serviced hop, including the first admitted side. If $d$ is the number of contacts, then the far frequency is $2^{-d}$ per original start. Transporting the circular reference by the public turns removes their effect on the comparison. The far conditional phase mean therefore equals the independently calibrated first comparison mean. [Signed vector transfer and path extension](../../stock_transport/Transport.lean)

The full sector-block instruments agree with this factorization and check both phase laws on the entire travel tape. The all-sign orbital contrast disappears upon discarding just $s_1$, since the unobserved signs exchange the two orbital laws. This closes a same-charge phase relay to a neighbouring owner on the retained comparison. The routes test whether this phase alone changes travel. Their complete sign and location laws are phase-independent. A native four-momentum comparison still needs an instrument that resolves phase-dependent travel and an independently calibrated energy increment on the same material. [Kick-blind position comparison](../linear_recoil/README.md) · [Finite mass shell](../../../../../../Lean/Geometry/MassShellKinematics.lean)

Read-only replay from the RER root. The second command checks the selected archive excerpts against USB.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_02.charged_gateway_phase.measure
.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_02.charged_gateway_phase.extract '/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129'
~~~
