# Level-indexed repair

Level-indexed repair v0.1 is the OPH reference repair law. A station with more than one unit pays a neighbour through its next door and passes along the records it holds. The payer records the issue. The neighbour records the receipt, advances its own clock and can pass the information on. Their two entries identify the same payment. The local rule applies at every sphere level. [Specification and worked exchange](SPEC.md) · [Pseudocode, memory layout and concrete examples](DETAILS.md)

The [executable-observer paper](../../../paper/executable_observer_construction.tex) studies the reference law’s repair, settlement and observer records. The [particle register](experiments/particle_identification/README.md) records which species its observers can distinguish. [Repair laws in RER](../README.md)

[How observers read time, distance, particles, entropy and gravity](OBSERVABLES.md) gives the common protocol and a worked Level 2 comparison.

[OpenRSI results and replays](openRSI/README.md) cover seven-party entropy inequalities, hidden memory and observer clocks. [OpenWave measurements](openwave/README.md) track the physical comparisons on this law.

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

### Start with these results

Each row is one reading with its own page, records and reader. The [scorecard](SCORECARD.md) states what each reading establishes and which premise is open.

| Result | Reading to reproduce |
| --- | --- |
| [Neighbours detect settlement with no stopping message](experiments/settlement_accounts/README.md) | A payer’s budget for its working doors and its neighbour’s count of arrivals differ on every causal cut by the unspent surplus plus the payments in flight. All contacts agree exactly at the complete record. [Lean proof](experiments/settlement_accounts/SettlementAccounts.lean) |
| [A sharp selection that keeps what it told apart](openwave/charge_profile/scattering/conditioning/README.md) | Observer 0 selects each of the eight subsets of three signs. On a selected pair its complete record agrees for both signs, and observer 5 names the sign afterwards. Disjoint selections add, and one selection after another is their intersection. [Finite instrument](openwave/charge_profile/scattering/conditioning/INSTRUMENT.md) |
| [Three neighbours read a hidden clock](experiments/transverse_survey/reciprocal_beams/boundary_range/free_return/triangle_clock/traffic_control/README.md) | The payments entering a region of four homes, three door settings and the grants forecast the withheld receipt count of the centre on all 5,120 flights. Without the door terms the forecast fails on 658 of 1,024. [Lean proof](experiments/transverse_survey/reciprocal_beams/boundary_range/free_return/triangle_clock/traffic_control/Traffic.lean) |
| [Two clocks at separate stations](experiments/clock_enclosures/README.md) | On complete Level 4, 512 intervals at 0 enclose 507 at 531, which enclose 502 at 0. The whole books exclude two steady clocks on paths maximizing elapsed time. |
| [Two observer clocks on a measured route](experiments/particle_identification/photon/static_response/six_ranges/echo_calibration/README.md) | With Bea’s first receipt date and an earlier calibration, the observers predicted 48 of 48 held return dates. Two paths give the same four endpoint work counts and different travel times. |
| [A work standard that transfers between instruments](experiments/particle_identification/charge/transfer/second/extension/continuous/whole_current/three/pointer/zero/reciprocal/TRANSFER.md) | A release at W locates a change to the boundary. Its readings let eight observers restore all 144 held source measurements across three changed apertures. |
| [A ruler made of returned work](experiments/transverse_survey/reciprocal_beams/boundary_range/free_return/triangle_clock/resistance/README.md) | The work that returns between two homes, read as a squared distance, converges to the effective resistance of the wiring. A [sixth observer’s reserved range](experiments/source_cone_geometry/free_release/ow26_closure/retained_source/overlap/pages/mixtures/source/phase_channel/boundary_probe/six_histories/work_survey/curvature/README.md) reads 195 to 198 counts against forecasts between 51 and 187, so the six observers’ work distances fit no single flat, spherical or hyperbolic three-space. |
| [A finite entropy ceiling, reached once](experiments/source_cone_geometry/free_release/ow26_closure/retained_source/overlap/pages/mixtures/source/phase_channel/boundary_probe/six_histories/README.md) | On a register of six histories the entropy of the dates and the mean logarithm of the histories a date leaves sum to at most log₂ 6. One of eight held windows reaches the bound. A [work survey](experiments/source_cone_geometry/free_release/ow26_closure/retained_source/overlap/pages/mixtures/source/phase_channel/boundary_probe/six_histories/work_survey/fixed_guide/volume_slice/README.md) reads the gain between entropy and area at a fixed mean work volume. |
| [One release, 1,839 paid contacts, one catcher](openwave/recoil_comparison/port_tracks/README.md) | On complete Level 4 a single released grant travels 1,835 to 1,839 paid contacts and reaches observer 4147 with no further grant admitted in flight. One grant there then buys a task that it does not buy with the source off. |
| [Rest work of one and two captures](experiments/particle_identification/energy/rest_pair/README.md) | The fewest outside grants for one fixed task are 2, 1, 1 and 0 for no capture, either capture and both. With one capture set to the 511 keV anchor, the pair reads 1,022 keV with zero excess. [Lean proof](experiments/particle_identification/energy/rest_pair/RestWork.lean) |
| [One additive unit at every working site](openwave/charge/coverage/all_sites/README.md) | On complete Level 0, 37 matched substitutions leave the pooled collection and every later payment direction unchanged, and an unequal substitution changes the response in 37 of 37 controls. Every additive reading of those records gives a grant the same value at every site. [Lean proof](experiments/particle_identification/charge/Charge.lean) |
| [Opposite donors on one receiving port](experiments/particle_identification/photon/static_response/mass_support/charged_probe/packet/same_port/README.md) | An observer receives one spendable job through the same port from either of two oppositely calibrated donors, and its first three unmarked records agree. A return inquiry separates the donors, and a prepaid upstream door removes that reading. |

### Records, settlement and consensus

Who holds which record, and when do two books agree?

| Experiment | Reading to reproduce |
| --- | --- |
| [Two observers and one original](experiments/order/ack_readout/README.md) | Identify the payment that lets Ada acknowledge a page Bea received, and check which clock reading changes when a sender’s priority changes. |
| [Accounts at settlement](experiments/settlement_accounts/README.md) | Compare each working door's budget and receipts. Check why the first 54 matched payments still leave a gap of 111. [Time a newly funded issue](experiments/settlement_accounts/WAIT.md) separately from the signal it carries. |
| [Local service control](experiments/local_service/README.md) | An asynchronous exchange between neighbours reproduces ordinary service without a shared sweep, simultaneous start, calendar or stopping query. The initial link orientations and receiver priorities stay supplied. |
| [Forecasting from one observer’s unfinished pulse](experiments/unmarked_observer/README.md) | The first 155 paid/received entries tell 0 which outlet counts will follow on the enrolled preparations. Two observers can achieve the same forecast at the smaller dose. |
| [Who remembers which door Ada used?](experiments/path_witness/README.md) | Ada sends Bea the same packet whether station 3 or Bea supplied the unit. Bea's own book shows entry 200 or 201 and settles it, while the other 35 working stations hold identical books. |
| [Counting exits a neighbour never receives](experiments/outlet_bounds/README.md) | From two tickets on one door, station 21 certifies three exits from a covered station without seeing its book. Unsealing the notebook confirms the three entries. |
| [Three ways for two units to arrive](experiments/field_capacity/README.md) | Station 2 sends the same two packets whichever two neighbours supplied its units. The two payees identify the suppliers from entries in their own books. |
| [Two released units exchange places](experiments/exchanged_pair/README.md) | Stations 0 and 8 each release a unit, and sixteen payments later each receives the other's. The intervening books establish which original arrived. The law attaches no serial number to either unit. |
| <a id="signed-returns-experiment"></a>[Signed returns](../signed_returns/README.md) | A memory experiment on level-indexed payments. Two listeners predict a third signed reading. A fourth distinguishes one source pulse from three. The additional comparison memory supplies the wave. [Experiment scorecard](../signed_returns/SCORECARD.md) · [Reference-law control](openwave/mario_wave/README.md) |

### Detectors and measurement

What can a station learn from one receipt, and what does a meter change?

| Experiment | Reading to reproduce |
| --- | --- |
| [Incident-port memory](experiments/port_memory/README.md) | All nine combinations of incident and ready door occur at Ada. Two candidate phase responses reproduce them and disagree on a coherent measurement. |
| [A downstream detector](experiments/downstream/README.md) | Read the report that reaches a second station. Compare a funded receiver with a withheld grant and with preparations of equal parked parity. |
| [A switched midpoint detector](experiments/sequential_response/README.md) | Station 2 recovers the middle sign of four flights. Read the endpoint with the meter off, on and complemented, then change its funding. |
| [Reading a parked signature in flight](experiments/moving_response/README.md) | Station 31 receives the same payment after a release at 11 or at 30, with its own history identical through entry 156. The upstream book at station 18 tells the two releases apart. |
| [One clock bit identifies a payment's source](experiments/carried_reference/README.md) | Station 51 has the same payment history in two preparations. The clock mark on its last receipt, 1700 or 1697, tells it which unit it is about to return. |
| [Two paid tests of a moving original](experiments/flight_detection/README.md) | After passing the original onward, station 51 admits a meter unit. It pays 72 when a reference passed twice before the original and 76 when the reference was withheld. A second detector at 103 reads independently, and all four destinations were forecast from earlier calibration. |
| [One arrival and an earlier clock entry](experiments/flight_effects/README.md) | Observer 8 receives the same unit from the same payer at the same clock reading in 502 trials. A report from clock 13 identifies the preparation. Two entries in its own notebook separate two mixtures that every reporting clock leaves alike. |
| [Could the three gateways reveal the Standard Model?](experiments/spectrometer/symmetry/README.md) | Two gateway commands generate the installed Standard Model Lie algebra. The payment books identify the gateway used and leave the response to a pair of reversible commands unrecorded, so all twelve single-command spectra admit a commuting rival. |

### Clocks and signals

Each clock is an observer’s own count of receipts. Which comparisons between clocks hold?

[An interval comparison](experiments/interval_balance/README.md) starts two payments together. One observer sees which arrives first or receives both before paying again. A second observer reads the result on a single payment. On a prepared Level 202 sphere, comparing 80 adjustable delays constrains their sums under explicit timing assumptions. The comparison leaves proper time open. [An earlier payment](experiments/interval_balance/PASSAGES.md) changes the reading after the unit has gone. A preset door and a misplaced unit test what the observer can infer about its cause.

| Experiment | Reading to reproduce |
| --- | --- |
| [Two decays on N’s own clock](experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/README.md) | Recover two decay rates from the same payments and check the 28-receipt predictions against a classical diffusion. |
| [B reads a neighbour’s clock](experiments/collective_current/phase_transport/paired_clock/three_axes/README.md) | Forecast five later detector answers from four received marks. Compare the joint readings with a rotating qubit. |
| [Two local signs and a second rhythm](experiments/collective_current/phase_transport/paired_clock/return_phase/README.md) | Predict the next two intakes and a clock report. Compare [two surrounding loops](experiments/collective_current/phase_transport/paired_clock/loop_test/README.md) and test the [energy cost of a sharp predictor](experiments/collective_current/phase_transport/paired_clock/return_phase/ENERGY.md). |
| [Stationary and travelling pairs](experiments/collective_current/phase_transport/paired_clock/README.md) | A later observer predicts the next three-payer intake on the same opening. [Three clock reports](experiments/collective_current/phase_transport/paired_clock/ECHO.md) distinguish a single branch by a delay that disappears with both branches. |
| [When a count travels](experiments/collective_current/phase_transport/paired_clock/TRANSFER.md) | A stationary reader can distinguish two preparations that send the same number of payments to a moving gate. Only five local payment records distinguish the two inputs. |
| [A pair returns](experiments/collective_current/phase_transport/paired_clock/CIRCUIT.md) | Two changes meet elsewhere and return together. The first observer detects the other meeting from a clock report. A second pair can hide it. |
| [Recover the spacing of four readings](experiments/clock_crossing/diamond/README.md) | Four interval counts recover 545 sampling schedules. [Three arms and two diagonals](experiments/clock_crossing/diamond/GEOMETRY.md) exclude direct travel at one speed between stationary points in three model spaces under an exact delivery threshold. |
| [Two identical journals and opposite clock ratios](experiments/clock_crossing/README.md) | A mark identifies an earlier receipt in 2,718 new readings. Two complete books can still leave the second crossing unresolved. [Three clocks constrain motion](experiments/clock_crossing/MOTION.md). |
| [Three local stops distinguish two clocks](experiments/payout_clock/README.md) | On opening 1486 two clocks at 23 predict an interval ratio below 0.18 or above 23/39. On the [complete Level 4 sphere](experiments/payout_clock/LOCAL.md), even all books within two contacts of both observers can miss the order. [One native label](experiments/payout_clock/LABELS.md) predicts the fourth order when both receipts arrive. |
| [Same clock readings, different signals](experiments/clock_crossing/two_lines/README.md) | Changing one distant door splits three labels that reached 1455 on the same payment. The payment sequence and clock reports at both readers still agree through the measurement. |
| [Paired clock readings](experiments/paired_ticks/README.md) | Two stations distinguish journeys with the same local exchanges. The twelve enrolled clocks require a relative Lorentz factor above 43 in a flat 3+1 chart if each keeps a steady rate. |
| [Two marks on one receipt](experiments/paired_fronts/README.md) | The same calibrated signal interval takes one, two or three receipts. [An independent return clock](experiments/paired_fronts/SILENCE.md) reveals a missing interval and predicts a later signal. [Clock test at 57 and 34](experiments/paired_fronts/CALENDARS.md) |
| [Two clocks on a line](experiments/paired_fronts/MOVING.md) | Opposite stations predict each other's return readings. The [fourth root of the transverse count](experiments/paired_fronts/VOLUME.md) fails a moving comparison. A [single released unit](experiments/paired_fronts/ROUTES.md) distinguishes equally early outlets by their hit probabilities. |
| [A circulating clock](experiments/return_comparison/README.md) | Read the order of local bursts three contacts away. Two exterior stations see an earlier report with the same final confirmation date. The pattern leaves no additional recoverable work. |
| [Two clocks on one optical release](experiments/return_comparison/optical/README.md) | A distant credit distinguishes missing inputs with identical local payments. [Duration bounds](experiments/return_comparison/optical/RESOLUTION.md) depend on which detector or delay comparisons transfer. |
| [Which clocks agree on the same paid returns?](experiments/interval_clock/README.md) | Ten registers agree on relative rates under stationary reciprocal travel with fixed endpoint costs. A lighter opening merges two returns. A [split interval](experiments/interval_clock/SPLIT.md) excludes a raw receipt clock for flat four-volume even with changing rates. |
| [Recovering a pulse sequence](experiments/interval_clock/pulses/README.md) | Two observers recover all 660 prepared sequences and starting doors with late reference replies. With early replies a third observer can complete the record in three bits. |
| [What does the next payer’s clock read?](experiments/collective_current/flight_clocks/README.md) | Forecast 3,000 held departure readings. Observer 7 reports how long it waited and tests how many transfers it can make during that wait. Two neighbours time successive returns on their own clocks. |
| [Two neighbouring clocks on one released probe](experiments/matter_clock/README.md) | Observers 17 and 28 each receive the same unit three times. A calibration in which every tick adds a fixed amount of one advancing probe phase forecasts that 28 sees its third receipt first. Observer 17 sees it first. |
| [Two local clocks on one moving probe](experiments/flight_geometry/README.md) | Stations 10 and 42 each record one tick while the probe completes a tick at the other. If each clock keeps a steady rate, the two enclosing paths cannot both maximize proper time in any compatible 3+1 geometry. |
| [Two local skies and a flat chart](experiments/flight_kinematics/README.md) | If twelve observers each keep a steady proper-time rate, a common Minkowski chart needs a relative Lorentz factor of at least 21 between two rest frames of one of them. Six angles between four light sources at two appointments would test that prediction. |
| [Can an advancing observer lose a distant station?](experiments/horizon_inference/README.md) | On bounded Level 202, observer 0 asks on its credit 48 and a register 55 doors away hears it on its own credit 13. The prompt reply returns on 50, and on 53 after the remote circuit waits one turn of its clock. Every reading comes from ordinary payments. |
| [Can the receipt dial run by itself?](experiments/collective_current/two_remaining/DIAL.md) | On two bounded Level 202 openings a freely running unitary clock needs at least 773 and 765 phases to reproduce observer 0’s three-position dial, under repeatable delays by contact and payer list. A counter driven by receipts needs three positions. [Two groups](experiments/collective_current/two_remaining/TICKETS.md) find 1,625 of 2,781 withheld tickets with no wrong call. A reader of order and grouping alone finds 2,755, so matching tickets establishes no physical clock. |
| [Six readers can recover missed appointments](experiments/collective_current/two_remaining/CADENCE.md) | Six stations locate all 3,281 tested deliveries of a fresh batch with one contact hidden in both directions. Four payments between two neighbours exclude a fixed positive time increment per payer in any common dating. [Changing one branch](experiments/collective_current/two_remaining/CROSSING.md) changes a later reply to an outside reader while the first response matches the control. |
| [Two intervals of three receipts at observer 67](experiments/collective_current/two_remaining/CLOCK.md) | If each directed contact has a repeatable delay, the later interval at 67 lasts 82 times as long as the earlier one. With unrestricted changes of delay the records admit equal intervals. |

### Space and geometry

Which geometries fit the order, ranges and bearings that observers record?

| Experiment | Reading to reproduce |
| --- | --- |
| [How many source fronts does a receiver see?](experiments/third_direction/README.md) | Sixteen four-source combinations give a conditional dimension test. Addressed relays on a line reproduce every entry when direct detection is relaxed. |
| [A third spatial direction from five sources](experiments/source_cone_geometry/README.md) | On complete Level 3, observer 7 receives a yes or no for each of five sources at 32 remote cuts. Any flat Minkowski description of those comparisons needs at least three spatial coordinates. Nested pages measure first arrivals, ranges and a free release. |
| [Which geometry can house four moving units?](experiments/four_body_field/README.md) | Three units suffice to distinguish a line from a plane by recorded order. Four-unit histories admit clocked 3+1 charts and a local prediction of every occupied door. |
| [Which neighbourhood supplies an area response?](experiments/transverse_survey/README.md) | Two observers obtain a signed response to both sources by comparing clock intervals on intersecting paths, while every single door loses at least one source setting. Nested pages survey reciprocal beams, return clocks and boundary ranges. |

### Energy, entropy and gravity

What work can observers recover, what does a boundary reveal, and how does a source change clocks and ranges?

| Experiment | Reading to reproduce |
| --- | --- |
| [Two independent energy and flow readings](experiments/energy_closure/README.md) | Two earlier work readings forecast the reversal of radial flow on a mounted charged mode. The held work distinguishes it from an additive free-momentum mixture. |
| [Regional entropy and area](experiments/regional_entropy/README.md) | Two bystanders read the same four paid messages. Changing the question changes the entropy slope, giving an independent area measurement a sign to test. |
| [Two reporters of one move](experiments/cut_variance/source_telemetry/reporters/README.md) | The date of the second answer can reveal another move. The two reporters can miss the same deadline together more often than independent delivery predicts. |
| [Two writers and a shared clock reading](experiments/source_cone_geometry/free_release/ow26_closure/retained_source/overlap/pages/mixtures/source/phase_channel/boundary_probe/six_histories/work_survey/fixed_guide/volume_slice/joint_records/paid_marks/two_jobs/README.md) | Payment order carries zero to two bits at the same receipt counts. One clock tells when the two answers agree. |
| [What a closed boundary reveals](experiments/cut_variance/README.md) | Observers who compare every payment across a closed boundary recover how many units were admitted inside, four on the bounded Level 202 run, while the sources move among eight enclosed sites. Nested pages measure source work, regional entropy and held shell readings on such boundaries. |
| [One observer reads both sources](experiments/source_clock_gravity/README.md) | At credit 1922, observer 18 is paid by 9 or 35 according to the funding of the nearby source, and a clock mark separates two preparations of the other source. Observer 48 measures a two-credit interval on its own probe during the same runs. |
| [Three observer clocks and two radar distances](experiments/source_cone_geometry/free_release/clock_ruler/README.md) | A receipt calendar fits 35 H-funded volleys per collar. [Reversing the payer](experiments/source_cone_geometry/free_release/clock_ruler/reverse/README.md) breaks that calendar. With [independent local clocks](experiments/source_cone_geometry/free_release/clock_ruler/local_phases/README.md) the reflector measures a wait of one or three turns, which accounts for the entire round-trip difference at equal transit time. |
| [Two clocks and a free flight at the same source](experiments/source_cone_geometry/free_release/ow26_closure/retained_source/shell_balance/wake/reporter/prepaid/exterior/stationary/circuit/held/radar/release_range/radar/source_preserved/pulse_train/same_source/README.md) | Forming C through its donor changes which of two observers’ three-receipt windows encloses the other. From a matching start, the reflector releases one unit whose second step turns inward. Another launcher turns outward. |
| [Work across the edge of the radial chamber](experiments/outer_binding/README.md) | Ada and Bea distinguish the mounted chamber from its optical rival by static measurements alone. The work from radius 19.9375 to 20 differs by 0.03200 to 0.05068 energy units, with no shape assumed for the potential. |
| [Must Ada know where the source is?](experiments/radial_origin/README.md) | Three energy readings on the mounted chamber predict the fourth with no centre, coupling, energy zero or bin length supplied. An inverse-distance potential passes. An inverse-square potential with its own fitted centre and strength misses. |

### Particles and charge

Which excitations can observers follow, and which readings identify them?

| Experiment | Reading to reproduce |
| --- | --- |
| [Particle identification on Level 202](experiments/particle_identification/README.md) | Follow a single timed release, measure the static response and compare the recoil of two coasting packets. Two bounds on electroweak coupling slopes would fix three charged-lepton gauge assignments under the stated quark and anomaly premises. |
| [A polarization measurement followed by work](experiments/particle_identification/photon/polarization/flight_analyser/complementary/passive/late_axes/absorption/README.md) | The same pulse reached the downstream witness and paid for one task after each positive, negative or unresolved answer. [Turning the plate](experiments/particle_identification/photon/polarization/flight_analyser/complementary/passive/late_axes/incidence/README.md) changes its measured incidence while preserving those optical answers. |
| [Bounded Level 202 observer trials](observer_trials/README.md) | Observer 0 receives the separate signal at credit 1954 and the original probe at 1955. In later continuations the two endpoints distinguish the source by the direction of 76 or 51 of 128 payments. |
| [Whole-sphere recoil](experiments/recoil/README.md) | Change the incoming direction at a station while the subsequent probe follows the same route. Test which momentum assignments those paired records exclude. |
| [Which particle paid the extra count?](experiments/collective_current/README.md) | Follow two distinct routes in one exposure. At 8, a switch set after the original leaves reaches the extra collector. A bounded Level 202 flight separates the routes across 1,554 additional payments. |
| [Forecasting four released units](experiments/three_source/README.md) | Sixteen single probes tell observer 0 which of 1,944 preparations it inhabits. A calibration made from single releases then forecasts the counts at all six outlets after a four-unit release, exactly in all 3,888 cases. |
| [What Ada and Bea can follow](experiments/particle_readings/README.md) | On complete Levels 1 and 4, Ada and Bea follow one unit of excess across four consecutive transfers. An earlier encounter admits two assignments to the exits. |
| [Can a catcher name the donor and detect a stop?](experiments/free_response/README.md) | Two payments meet again with their whole signed change across two neighbouring registers, and a [count bound](experiments/free_response/composite/BOUND.md) excludes one register holding both. From the two receipts and their payers’ earlier entries, observers [recover both funding sites](experiments/free_response/composite/BALANCE.md) in all 12,274 meetings. An immediate local replacement of a payment leaves no remote trace. |
| [A travelling change in the order of payments](experiments/collective_current/phase_transport/README.md) | Two first doors and one transfer of funding prepare a change in the order of payments that crosses several observers with zero change in total stock. At register 65180 the third group of payers gives its sign, and a [comparison across the panel](experiments/collective_current/phase_transport/LIFT.md) rejects the incomplete launches that fool this short reading. [Opening the input doors separately](experiments/particle_identification/matter/signed/order_probe/README.md) identifies who supplies an extra payable job at 65180. [Two changes](experiments/collective_current/phase_transport/MOVING.md) meet, split and meet again at a new reader. On a regular region of contacts, [a group of changes](experiments/collective_current/phase_transport/ENCLOSURE.md) that moves arbitrarily far, stays bounded in size and leaves no change behind has zero excess in every conserved additive reading of holdings and doors. |
| [A pair leaves 67 and comes back three receipts later](experiments/collective_current/two_remaining/README.md) | On complete Levels 1 and 2 the last two units meet in 43 of 128 ordinary settlements and meet again in nine. One pair returns to observer 67 after 164 payments on either route. With [ten books closed](experiments/collective_current/two_remaining/HIDDEN.md), 35 neighbours give one answer for 120 of 132 later departures on six fresh openings, where always naming all three contacts is right on 100 of the 132. |
| [Two surplus units carry one sign](experiments/particle_identification/charge/transfer/PAIR.md) | Two grants at one station bring the whole signed change, a calibrated inventory modulo three, and the only payable task to a second station. A split launch and a neutral control give identical payment records at every observer outside the two launch stations. On a changed apparatus one further grant lets a distant receiver distinguish them. |
| [Which launch did the optical receiver see?](experiments/particle_identification/matter/signed/catch_return/STARTS.md) | On each of two prepared Level 202 guides more than 5,000 launch sites give the same eleven local payment books, and twelve comparisons of upstream books locate the source. [Receiver W](experiments/particle_identification/matter/signed/catch_return/INPUTS.md) signs the same job with no launch at all, and one paid test at 32676874 distinguishes that case. |

### Benchmark comparisons

| Experiment | Reading to reproduce |
| --- | --- |
| [OpenWave comparisons](openwave/README.md) | Follow all 31 measurements back to their premises. Replay the free-flight, charge, optical and collection controls used in the assessment. |

The [candidate scorecard](SCORECARD.md#openwave-standing) grades all 31 OpenWave measurements locally and connects each OPH requirement to observer records, apparatus and remaining premises. The [public data release](https://floatingpragma.ai/experiments/) holds the settled runs cited in the papers. Its identifier is `20261227-lir-v1`. The follow-up trials here identify their own openings and comparison data.
