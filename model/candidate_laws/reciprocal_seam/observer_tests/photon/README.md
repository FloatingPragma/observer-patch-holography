# Can a remote excitation change a booked receiver's own detector?

We selected native observer 5 as the registered Level 2 sphere's lowest-address observer with an acquired held-stock detector. Observer 14, selected by the same rule at the next address, served as the replication receiver. Both had an active calibrated hand, all three primary seam comparisons, a stock analyzer and a completed journal of 317 origins. Their material appointments recorded exposures of 98π/6 outbound and 182π/6 on return in native units. Each completed 23 productive journal repairs and sealed at version 24. [Measured records](results.json)

For sources we chose the lowest eligible native address at each of the two nearest distinct enrolled distances from observer 5, requiring a held stock, an uncopied phase reading and separation of at least two enrolled gateways from both receivers. The same geometry supplied the arrival forecast before each intervention. We compared the same receiver's complete 48-byte material record under matched source preparations. Each source ran all 156 non-idle booked port words against idle for every one of the 24 receiver code analyzer settings. The source, enrollment, local stocks and detector random draws were paired across the two arms of each word comparison. [Native intervention and journal replay](run.py)

| Source | Receiver | Enrolled distance | Version of changed initial load in load control | Source-word/receiver-analyzer comparisons | Changed receiver material records |
|---|---|---:|---:|---:|---:|
| 99 | 5 | 4 | 4 | 3,744 | 0 |
| 74 | 5 | 5 | 5 | 3,744 | 0 |
| 99 | 14 | 5 | 5 | 3,744 | 0 |
| 74 | 14 | 8 | 8 | 3,744 | 0 |

Changing the initial sharp loads generated two different journal entries at each receiver at exactly the forecast versions. Reversing the subsequently measured phase at either source flipped that source's reunion detector. All 320 complete journals and both receivers' material rows stayed identical. For these two source addresses the booked held-stock bits also stayed constant across the 156 word trials at their fixed native source analyzers and common draws. Observer 14 registered changed held-stock bits in 103 of 3,744 local word/analyzer comparisons versus idle. Observer 5 registered zero at this seed. These counts cover an enumerated setting menu at fixed draws. [Results and source arms](results.json)

We then repeated the previously identified source 52 pulse as a positive emission control. With source analyzer 23 held fixed, its corrected bit changed from one to zero between trials 0 and 26. Observer 55 recorded the same change at the booked receiving port. For each of 24 local analyzer settings, observers 5 and 14 retained identical material readings across the source arms. Both learned source 52's original sharp load at version 14. Agreement on the sensor bit between the booked neighbouring observers therefore coexists with the later remote delivery of the initial origin tag. [Original positive control](../../particles/individual_readout.md) · [Replication receipt](results.json)

The finite result follows directly on this interface. At a booked held-stock receiver, the two calibrated stock probabilities use its own signed chart, trial and analyzer. The hand probabilities use its own booked exposures. Every source intervention in the table preserved these inputs at the designated receivers. The journal recursively copies initial sharp readings over enrolled gateways, so fixed initial values and enrollment fix every subsequent journal under these source-only terminal changes. Thus these source operations cannot supply the remote first-arrival premise for a photon on this receiver interface. The tests provide neither a free transverse radiation measurement nor an emission-to-arrival material clock interval. An electromagnetic excitation elsewhere in the candidate would require an identified local release and a receiver effect sensitive to it across calibrated ranges. [Native hand and held-code probabilities](../../coupled/coupled_run.cpp) · [Versioned repair](../../engine.py)

From the RER root, run `python3 -B -m model.candidate_laws.reciprocal_seam.observer_tests.photon.run`. The optional `--tables` argument accepts the authenticated native binary response table.

## Level 202 two-path speed test at observer 0

We selected the two shortest distinct round-trip tag routes with a booked held-stock source, before examining any pulse response. Near and far describe their recorded service durations. The source offsets share the registered Level 202 address base. A timed electromagnetic return at observer 0 would have to change a receiving detector when the identified source pulse changed. A change at the source's booked partner verifies the intervention at that partner. [Native intervention and returning tags](two-path-emission.json)

| Reading | Near path | Far path |
|---|---:|---:|
| Source offset | 1597151106 | 1597151115 |
| Enrolled links to observer 0 | 1 | 2 |
| Round-trip tag on observer 0's added clock, pulses | 1.95376 | 3.96423 |
| Matched non-idle source settings tested against idle | 3,744 | 3,744 |
| Settings changing the booked partner's copy | 0 | 130 |
| Timed electromagnetic returns at observer 0 | 0 | 0 |

The observer's added timing instrument resolved a **2.01047-pulse difference** between the tagged services. The tags returned at versions 2 and 4, the earliest eligible round trips over their respective one- and two-link paths. This establishes how fast an identified report can spread in the tested repair protocol. Interpreting a protocol round trip as prompt null flight also needs an independently identified light cone and accounted turnaround delay. The native trial at the far source changed the raw booked bit in 130 settings, including two changes of the chart-corrected bit. Its copy went to offset 1597151112. Observer 0 at offset 1597151118 had no booked detector stock and received no copy from either source. The two inputs to a physical speed ratio, a candidate flight-time difference and an independently certified null flight-time difference, remain unmeasured on these paths. [Source and detector receipt](two-path-emission.json) · [Clock and ranging assumptions](../../clocks/UNITS.md#what-speed-observers-can-determine-without-choosing-a-second)

The timing uncertainty on that 2.01047-pulse difference is ±0.24194 at simultaneous 99% coverage under the registered clock-count model. The near route uses central slot 0 and the far route uses slot 2. A physical speed comparison across those routes also requires isotropic propagation in the observer's local frame or an independent control for direction. [Individual paths and clock bounds](two-path-routes.json)

As a sensitivity check, we supplied a flat stationary apparatus with two reflectors, an independent unit-speed reference and known turnaround delays. The v3 clock detector sampled two quadratures and the estimator used only the resulting hand readings and turnaround corrections. For supplied speed ratios 1 and ½ it recovered **0.99942 [0.97071, 1.02897]** and **0.50060 [0.48973, 0.51163]** respectively. The intervals have simultaneous 99% coverage under the control's detector model. Ignoring the unequal delays would have put the equal-speed reading at 0.66624. These are checks on the instrument in the specified reference apparatus. [Clock-meter control](two_path_meter.py)

We also placed an explicitly supplied travelling field on the same Level 202 paths. Opposite signed preparations distinguish a field arrival from a relay tag. With an ideal first-nonzero detector, the signed field returned at layers 2 and 4 under the normal update, and 4 and 8 when updated every other layer. The independently propagated tag returned at 2 and 4 in both cases. The differential speed ratios against this graph reference were exactly 1 and ½. Parking the field left both signed returns absent. This checks the paths and detector using added field dynamics, an immediate reflector and a common layer clock. [Signed-field control on the two paths](../../experiments/phase_arrival/two_path_field_control.py)

The field control exposes a bias in estimating speed from the first *detectable* signal. The normal-speed front had signed contrast 1/8 on the near leg and 1/128 on the far leg. With a 1% threshold the far front fell below sensitivity. The same field then registered returns at layers 2 and 6, giving an apparent ratio of ½. Any future physical measurement needs a sensitivity bound at both paths to distinguish delayed detection from slower propagation. [Threshold and parked-field results](../../experiments/phase_arrival/two-path-field-control.json)

From the RER root, point `MATERIAL` at the published radius-3,000 Level 202 material and `TABLES` at the native binary response table. The intervention verifies the input digests and its deposited receipt. [Run register](../../../../../docs/research/LSS202_DATA.md) · [Table generator and hash](../../experiments/neutral_current/native_preparation.py)

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.observer_tests.photon.two_path_emission "$MATERIAL" "$TABLES" --verify
python3 -B -m model.candidate_laws.reciprocal_seam.observer_tests.photon.two_path_routes "$MATERIAL" --verify
python3 -B -m model.candidate_laws.reciprocal_seam.observer_tests.photon.two_path_meter
python3 -B -m model.candidate_laws.reciprocal_seam.experiments.phase_arrival.two_path_field_control "$MATERIAL" --verify
```

## Photon identification across the certified Level 202 slice

[Native flight timing on LDC footprint 4290827250](NATIVE_FLIGHT_TIMING.md) checks the specific electric lead on its original booking. None of the 156 non-idle words changes the booked receiver's material record. The formation partner has a spin-correlation read but no arrival clock. No speed in the reconstructed volume is identified.

[Two-baseline release test](FLIGHT_BASELINE_TEST.md) checks a source-local turn with and without the mobile lower stock on the same footprint. It also separates the geometric survey from the signal. Two exact placements match the available local loop angles and equal seam lengths but disagree on the far range. [Transverse helicity test](TRANSVERSE_HELICITY.md) distinguishes the guide's one scalar channel from two circular field modes at a fixed propagation direction.

The Standard Model benchmark is a massless, electrically neutral spin-1 colour singlet. Spin 1 here has the two physical helicities +1 and −1. The colour singlet carries the trivial representation of colour SU(3). In v3 the local candidate is a material detector response to a booked pulse. Demonstrating the benchmark requires measurements or discharged theorem premises for the same released mode. The code-stock electric analyzer and the clock's two quadratures probe other observables. [Photon identification criteria](IDENTIFICATION.md)

At the native layer each echosahedron is one observer. Two native observers overlap when they are directly connected at a seam. Their comparison records tell us whether they actually used that connection for a particular handoff. A registered initial load reached observer 0 through 3,000 enrolled handoffs at journal version 3,000. Two admissible dispatch orders reproduced every handoff. Each supplying comparison used the preceding version, so one seam per dependent update is the native causal speed bound. This test requires only the local records of connected native observers. [Level 202 route and replay](../../runs/level202-r3000/level202-central.json)

A copied fact can travel through many cells while the defect that first produced it stays at one location. Tracking a moving defect requires successive measurements that identify that defect at different locations. Stable regularities in the native consensus records are the proposed basis for the effective spacetime description, its larger observer patches and their federations. In that description, macroscopic observers in relative motion can assign different velocities to a timelike excitation. A vacuum photon lies on the null boundary of every local inertial frame. Connecting the two speeds requires the same emission and reception on the native causal front and in the reconstructed geometry. Identifying an individual photon additionally requires an electromagnetic mode and a quantum-sensitive record or a theorem establishing them. [Effective frame transitions](../../../../../Lean/Geometry/LorentzOverlapCocycle.lean#L23) · [Electromagnetic mode theorem](../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1811)

We searched all 13,504,501 reporting observers. The slice contains 2,438,101 native incoming material copies in the reporting core. Each came from one booked neighbour. For each of the 2,273,157 core receipts from held-stock sources we compared the realized pulse setting to idle with the same analyzer and detector draws. Exactly 63,000 copies changed in at least one detector arm. No reporting observer received material copies at two distinct enrolled ranges. This counts all incoming copies, including 555 booked outside the reporting core and received inside it. The registered boundary check gives zero reporting observers with possible exterior dependence at terminal readout. [Slice-wide matched intervention and boundary census](slice-flight-census.json)

We also tested whether low signal contrast explained the earlier zero switched bits at the near source. On fresh matched preparations of the two actual bookings, their respective receiving neighbours resolved electric-direction detector contrasts of 0.18939 and 0.18853, with simultaneous 99% uncertainty ±0.00206. The hypercharge controls both included zero. Those results establish sensitivity of the booked held-code comparison to the electric direction at both locations. Observer 0 was neither booked receiver. The two readings give no physical helicity or speed for an arriving excitation. [Sensitivity replay and controls](leading-edge-sensitivity.json)

In the full-history test, changing the farther source from idle to trial 76 at analyzer 2 changed its booked peer's copy from 10 to 9. The 12 material columns used by observer 0's journal agreed in both arms at the affected sites. All other sites shared the certified primary records and bookings. One full native kernel evaluation therefore supplied both journals and reproduced the archived digest exactly. Observer 0 received **13,113,716 origin records through version 3,000** with the same values, arrival versions and ingress slots under both settings. The changed material response was detectable by the booked neighbour and absent from observer 0's sharp history throughout the certified window. [Full-history experiment](full_history_intervention.py) · [Matched result](full-history-intervention.json)

Reproduce the full-core, repeated detector and individual-history comparisons from the RER root. `CONTRACT` is the native table's companion `table-contract.json`. The full-history replay uses the registered C++ journal kernel on the common input.

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.observer_tests.photon.slice_flight_census "$MATERIAL" "$TABLES" --verify
python3 -B -m model.candidate_laws.reciprocal_seam.observer_tests.photon.leading_edge_sensitivity "$MATERIAL" "$TABLES" "$CONTRACT" --verify
python3 -B -m model.candidate_laws.reciprocal_seam.observer_tests.photon.full_history_intervention "$MATERIAL" "$TABLES" --verify
```
