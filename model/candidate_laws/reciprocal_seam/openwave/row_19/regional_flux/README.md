# What entered the region where observers measured the correlation?

Observers 1 and 3 share the seam where the reversible inverse consumes more work when the source orientations agree more often. Before that intervention, their neighbours can account for every unit of stock entering or leaving. The mean signed transfer is zero in either preparation. Its variance falls from 1/2 to 1/4 squared stock units. A separate ordinary work meter at each boundary contact can recover **one apparatus gap on average** in either preparation. Their joint readings show which additional term a proposed resting interaction energy would need in its regional energy balance. [Boundary readings](readings.json) · [Driven inverse at 1–3](../CONNECTED_WORK_AND_NEUTRALITY.md)

## Four source words, one region

Observer 13 reads the orientations of seams 0–16 and 1–25. Write these bits as \(x,y\). The experiment compares the same four deposited 80-observer histories in the ratios (4,4,4,4) and (6,2,2,6). Both individual bits are balanced. For each station, the reader verifies the full sequence of local loads against the reciprocal endpoint and checks it against the initial and released stock. Every opportunity on the four exterior wires is retained, including the declined contact. The enclosure consists of stations 1 and 3 in all arms. [Deposited material and journals](../../row_26/boundary-survey-records.npz) · [Source authentication](../overlap_meter.py) · [Boundary replay](measure.py)

| Source word | Out at 1→25 | In at 0→3 | Total stock at 1 and 3, start → finish | Both finish with one unit | Ordinary boundary work clicks |
| --- | ---: | ---: | --- | ---: | ---: |
| 00 | 0 | 0 | 0 → 0 | 0 | 0 |
| 01 | 1 | 0 | 2 → 1 | 0 | 1 |
| 10 | 0 | 1 | 0 → 1 | 0 | 1 |
| 11 | 1 | 1 | 2 → 2 | 1 | 2 |

At contact depth 9, station 1 sends a unit to 25 when \(y=1\). At depth 26, station 3 receives one from 0 when \(x=1\). The interior quiet contact at depth 36 corroborates both final loads. The two endpoint copies fix each contact's depth. These values order the observations without converting depth to proper time. In each arm, final stock equals initial stock plus incoming units minus outgoing units. Changing the two-site material rule to return both inputs on every enrolled opportunity, with the same initial loads, offered contacts and order, gives zero transfers and zero simultaneous single loads on release. Replaying the ordinary rule reconstructs every native site's prepared-to-released load sequence at its enrolled offers. [Ordinary booking and transfer](../../../coupled/coupled_run.cpp) · [Changed-rule control](measure.py)

The work comparison uses a fresh matched copy for each enrolled crossing opportunity. The two owners supply their incoming sharp loads to the ordinary forward repair pickup, with its empty weight and lower load in its first port. Each successful vacancy-and-double repair delivers one gap to a second load. Tests of quiet pairs and the declined opportunity are retained. The sum of those separate simulated pointer readings has mean one in both mixtures. Its variance increases from 1/2 to 3/4 squared gaps. The signed stock variance decreases because each word-11 trial contains both an entry and an exit. No weight was attached during the undriven history. The gap is the apparatus unit. An independent comparison to mechanical work per proper distance would give the stress measurement its physical normalization. [Reversible pickup and secondary load](../../../thermal_probes/work/work_probe.py) · [Independent work-stroke calibration](../../row_02/tagged_energy.py)

## A local conservation test for a proposed resting energy

Let \(r_e^{xy}\) denote an exterior contact's complete pair of primary contact words, its certified depth and both owners' initial and terminal loads. At each fixed edge, one of \(x,y\) drops out of that record. For any fixed function \(F_e\) of the record, its contrast is therefore zero. The calibration, the signed direction and the weight assigned to a given edge can all differ by edge. The result extends by addition to the whole boundary,

\[
\Delta\left\langle\sum_{e\in\partial R}F_e(r_e)\right\rangle
 = \frac18\sum_{e\in\partial R}
    \left[F_e(r_e^{00})-F_e(r_e^{01})-F_e(r_e^{10})+F_e(r_e^{11})\right]=0.
\]

The program checks the required paired equalities explicitly on all four exterior wires. Among all 120 wires, only the interior seam 1–3 has a changed single-edge distribution in this instrument. A joint function of several contact words at one station falls outside this additive class. Observer 3 can distinguish the two mixtures by combining its own seam records. The ordinary site energy assignment \(\sum_{i\in R}(q_i-1)^2/2\) in apparatus gaps also gives the same mean change, −1/2 gap, in both arms of the ensemble comparison. That site assignment includes the ordinary strict-repair gap. [Universal result for arbitrary tariffs, `additive_boundary_contrast`](BoundaryContrast.lean) · [Edge words and site readings](readings.json)

For a candidate energy \(U_{1,3}=\kappa\,\mathbf1_{q_1=q_3=1}\), with \(\kappa\) an energy in the same calibration, the initial indicator vanishes in every arm. At depth 26 its mean is 1/4 or 3/8. The proposal therefore adds \(\kappa/8\) to the **difference of regional energy gains**. A first law using the measured additive boundary class and the ordinary site assignment requires an independent connected contribution of exactly \(\kappa/8\), for example in work on the region or a second storage term with opposite change. With no such contribution, the balance requires \(\kappa=0\) for this ansatz. An independent interaction-energy measurement could supply this term. Conservation alone does not choose \(\kappa\). [Regional budget, `connected_budget`](BoundaryContrast.lean)

## Comparing the same incoming transfer with an empty or occupied neighbour

In words 10 and 11, station 0 offers the same double to station 3's vacancy at contact depth 26. The two source preparations differ in the load independently recorded at station 1. We tested both registered weight models on replicas at this opportunity. The site meter reads only the changing two stocks. The bond meter includes **all** enrolled edges incident on either of them, including 1–3. Both use the same empty weight and secondary gap. Other incident owners keep their native loads. The receipt gives both meters' full weight trajectories and secondary-load outcomes on all four words. [Conditional measurements and held controls](readings.json) · [Meter definition](../../../thermal_probes/work/work_probe.py)

| Stock held at station 1 during the 0→3 transfer | Site weight gain | Incident-bond weight gain | Bond meter delivers a secondary gap |
| --- | ---: | ---: | --- |
| Empty, native word 10 | 1 gap | ½ gap | No |
| Single, native word 11 | 1 gap | ½ gap | No |
| Double, imposed on a copy of either word | 1 gap | 1 gap | Yes |

The bond instrument can register a neighbouring stock. Holding a double at station 1 puts a second vacancy–double contrast on edge 1–3 before the stroke. The repair removes both contrasts, so the bond pickup can deliver its full secondary gap. On the native histories the empty and single neighbour both give the same half-gap response. Words 00 and 01 have a quiet 0–3 opportunity, and both added weights retain zero. This directly excludes a conditional mean work difference on these two specified instruments at the transfer where the joint occupancy forms. A reversible physical strain or momentum comparison would require its own calibration to resting stress. [Two-ended receipt and pointer calculation](measure.py)

## An enclosing cut for the gravity proof

The union of the named origins received by observers 1 and 3 through journal version three contains 16 stations, including all four source endpoints. During the entire primary history it has **zero strict stock transfers across its boundary in every arm**, with 2, 2, 3 and 3 transfers fully inside. The version-two union has ten stations and registers one crossing in each of words 10 and 11. Observer 13's separate version-eight region encloses 66 stations and has zero strict crossings in every arm. The deposit includes all 11 union cuts and all 12 cuts of observer 13, with incoming and outgoing transfers counted separately. A reciprocal journal-challenge reader at the boundaries of the two-station patch also gives 2, 2, 2 and 10 local version units for the round trips, unchanged across source words and launch directions. [All cuts and replies](readings.json) · [Challenge protocol](../../row_26/regional_ranging.py)

The 16-station cut is a candidate region in which to measure total energy, including supports. Stock can be at rest while boundary supports exert force. To use the static virial theorem, observers need a proper chart and independently calibrated momentum impulses or tractions, including those at the supports. They must bound the boundary moment and the residual force throughout the measured stationary window. The proof then relates integrated pressure to those readings and the calibrated field equation relates total energy and pressure to the exterior gravitational flux. Zero stock crossing and constant journal echo times leave both the traction moment and the proper volume undetermined. [Finite force, pressure and mass-flux theorems](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StaticMassFlux.lean) · [Proper-area measurement conditions](../../row_26/SHARED_GEOMETRY.md)

All figures are exact frequencies or arithmetic on four finite simulated preparations at the specified weights. The weights are preparation choices. The experiment gives neither a signed active mass nor a stable neutral massive excitation for OW-19. From the research repository root, replay the observations and check the finite implications with the configured Python and Lean environments.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_19.regional_flux.measure --verify
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_19/regional_flux/BoundaryContrast.lean)
~~~
