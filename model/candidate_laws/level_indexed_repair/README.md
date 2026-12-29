# Level-indexed repair

Level-indexed repair v0.1 is the OPH reference repair law. A station with more than one unit pays a neighbour through its next door and passes along the records it holds. The payer records the issue. The neighbour records the receipt, advances its own clock and can pass the information on. Their two entries identify the same payment. The local rule applies at every sphere level. [Specification and worked exchange](SPEC.md) · [Pseudocode, memory layout and concrete examples](DETAILS.md)

The [executable-observer paper](../../../paper/executable_observer_construction.tex) studies the reference law’s repair, settlement and observer records. The [particle register](experiments/particle_identification/README.md) records which species its observers can distinguish. [Repair laws in RER](../README.md)

## Settle a screen

From the RER repository root, with Python 3.10 or later, NumPy and a C11 compiler available as `cc`, run

```sh
python3 -m model.candidate_laws.level_indexed_repair --level 0
python3 -m model.candidate_laws.level_indexed_repair --level 0 --placement 12 --journal Ada
python3 -m model.candidate_laws.level_indexed_repair --level 0 --placement 12 --journal Bea
```

The last two commands give the observers’ separate books for the same opening, each numbered from version 0. Bea records a payment at version 5 and Ada receives it at version 6. Both record the return at version 7. Match the shared contact identifier before comparing their local clock readings. [Recorded entries](experiments/receipt_memory/neighbours.json)

The CLI prepares whole spheres at levels 0–5. `--level 202` settles the included 3,226-home patch with its stated absorbing boundary. `--help` lists changes to funding, initial directions and receiving priority, the two-shot laboratory, and checkpoint and resume options.

## Reproduce the measurements

From this candidate directory, run `python3 -B verify.py` for the core checks. Use `python3 -B verify.py --full` for the extended comparisons. The experiment pages give their own acquisition or replay commands and dependencies.

| Experiment | Reading to reproduce |
| --- | --- |
| <a id="signed-returns-experiment"></a>[Signed returns](../signed_returns/README.md) | A memory experiment on level-indexed payments. Two listeners predict a third signed reading. A fourth distinguishes one source pulse from three. The additional comparison memory supplies the wave. [Experiment scorecard](../signed_returns/SCORECARD.md) · [Reference-law control](openwave/mario_wave/README.md) |
| [Two observers and one original](experiments/order/ack_readout/README.md) | Identify the payment that lets Ada acknowledge a page Bea received, and check which clock reading changes when a sender’s priority changes. |
| [Bounded Level 202 observer trials](observer_trials/README.md) | Observer 0 receives the separate signal at credit 1954 and the original probe at 1955. In later continuations the two endpoints distinguish the source by the direction of 76 or 51 of 128 payments. |
| [Particle identification on Level 202](experiments/particle_identification/README.md) | Follow a single timed release, measure the static response and compare the recoil of two coasting packets. Two bounds on electroweak coupling slopes would fix three charged-lepton gauge assignments under the stated quark and anomaly premises. |
| [Whole-sphere recoil](experiments/recoil/README.md) | Change the incoming direction at a station while the subsequent probe follows the same route. Test which momentum assignments those paired records exclude. |
| [Accounts at settlement](experiments/settlement_accounts/README.md) | Compare each working door's budget and receipts. Check why the first 54 matched payments still leave a gap of 111. [Time a newly funded issue](experiments/settlement_accounts/WAIT.md) separately from the signal it carries. |
| [Paired clock readings](experiments/paired_ticks/README.md) | Two stations distinguish journeys with the same local exchanges. The twelve enrolled clocks require a relative Lorentz factor above 43 in a flat 3+1 chart if each keeps a steady rate. |
| [A circulating clock](experiments/return_comparison/README.md) | Read the order of local bursts three contacts away. Two exterior stations see an earlier report with the same final confirmation date. The pattern leaves no additional recoverable work. |
| [Two clocks on one optical release](experiments/return_comparison/optical/README.md) | A distant credit distinguishes missing inputs with identical local payments. [Duration bounds](experiments/return_comparison/optical/RESOLUTION.md) depend on which detector or delay comparisons transfer. |
| [Two marks on one receipt](experiments/paired_fronts/README.md) | The same calibrated signal interval takes one, two or three receipts. [An independent return clock](experiments/paired_fronts/SILENCE.md) reveals a missing interval and predicts a later signal. [Clock test at 57 and 34](experiments/paired_fronts/CALENDARS.md) |
| [Two clocks on a line](experiments/paired_fronts/MOVING.md) | Opposite stations predict each other's return readings. The [fourth root of the transverse count](experiments/paired_fronts/VOLUME.md) fails a moving comparison. A [single released unit](experiments/paired_fronts/ROUTES.md) distinguishes equally early outlets by their hit probabilities. |
| [Incident-port memory](experiments/port_memory/README.md) | All nine combinations of incident and ready door occur at Ada. Two candidate phase responses reproduce them and disagree on a coherent measurement. |
| [A downstream detector](experiments/downstream/README.md) | Read the report that reaches a second station. Compare a funded receiver with a withheld grant and with preparations of equal parked parity. |
| [Regional entropy and area](experiments/regional_entropy/README.md) | Two bystanders read the same four paid messages. Changing the question changes the entropy slope, giving an independent area measurement a sign to test. |
| [Forecasting from one observer’s unfinished pulse](experiments/unmarked_observer/README.md) | The first 155 paid/received entries tell 0 which outlet counts will follow on the enrolled preparations. Two observers can achieve the same forecast at the smaller dose. |
| [Which geometry can house four moving units?](experiments/four_body_field/README.md) | Three units suffice to distinguish a line from a plane by recorded order. Four-unit histories admit clocked 3+1 charts and a local prediction of every occupied door. |
| [Which particle paid the extra count?](experiments/collective_current/README.md) | Follow two distinct routes in one exposure. At 8, a switch set after the original leaves reaches the extra collector. A bounded Level 202 flight separates the routes across 1,554 additional payments. |
| [What does the next payer’s clock read?](experiments/collective_current/flight_clocks/README.md) | Forecast 3,000 held departure readings. Observer 7 reports how long it waited and tests how many transfers it can make during that wait. Two neighbours time successive returns on their own clocks. |
| [Which clocks agree on the same paid returns?](experiments/interval_clock/README.md) | Ten registers agree on relative rates under stationary reciprocal travel with fixed endpoint costs. A lighter opening merges two returns. A [split interval](experiments/interval_clock/SPLIT.md) excludes a raw receipt clock for flat four-volume even with changing rates. |
| [Recovering a pulse sequence](experiments/interval_clock/pulses/README.md) | Two observers recover all 660 prepared sequences and starting doors with late reference replies. With early replies a third observer can complete the record in three bits. |
| [A switched midpoint detector](experiments/sequential_response/README.md) | Station 2 recovers the middle sign of four flights. Read the endpoint with the meter off, on and complemented, then change its funding. |
| [Two independent energy and flow readings](experiments/energy_closure/README.md) | Two earlier work readings forecast the reversal of radial flow on a mounted charged mode. The held work distinguishes it from an additive free-momentum mixture. |
| [How many source fronts does a receiver see?](experiments/third_direction/README.md) | Sixteen four-source combinations give a conditional dimension test. Addressed relays on a line reproduce every entry when direct detection is relaxed. |
| [OpenWave comparisons](openwave/README.md) | Follow all 31 measurements back to their premises. Replay the free-flight, charge, optical and collection controls used in the assessment. |

The [candidate scorecard](SCORECARD.md#openwave-standing) grades all 31 OpenWave measurements locally and connects each OPH requirement to observer records, apparatus and remaining premises. The [public data release](https://floatingpragma.ai/experiments/) holds the settled runs cited in the papers. Its identifier is `20261227-lir-v1`. The follow-up trials here identify their own openings and comparison data.
