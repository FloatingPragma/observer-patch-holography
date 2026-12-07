# The causal past of two Level 202 observers

On 379 native events one smooth vacuum Einstein domain reproduces all 71,631 credited pair comparisons and all 32 calibrated elapsed readings of the four reporters. Accelerated trajectories in a flat metric fit these readings too. Six direct brackets calibrate the four hands and 56 held comparisons pass. [Full construction and clock comparison](../../openwave/row_28/comoving_echo/shared_order/einstein_domain/README.md)

Four Level 202 reporters reconstruct one acyclic credited order on 379 covered events. The 185 events common to all four carry the same predecessors. A finite theorem gives uniqueness on these covered histories for a fixed event identity and past-complete dependency rule. Counting all consultations gives a different causal relation. The physical signal and proper-clock identifications remain open. [Past-complete gluing, two frame descriptions and an independent clock test](../../openwave/row_28/comoving_echo/shared_order/README.md)

The [minimal causal-reading comparison](CAUSAL_READING.md) checks the exact (3+1) chart on both electric cuts and identifies the first direct dependence that separates productive ancestry from all consultations.

Observer 0's first 16 productive updates incorporated 343 other observers' original readings and retained its own. Reproducing each supplying observer's preceding journal exposes the record dependencies behind those 344 origin facts. The complete past of observer 0's sixteenth update contains 1,951 preparation and commit events at the same 344 observers. Its 5,878 direct dependencies comprise 1,607 local preceding snapshots and 4,271 peer snapshots that delivered new readings. [Audit receipt](observer-past.json)

| Central tip version | Events in its past, including the tip | Events between the central preparation and tip, inclusive | Incomparable pairs in that interval |
|---:|---:|---:|---:|
| 4 | 49 | 19 | 90 |
| 8 | 271 | 78 | 1,755 |
| 16 | 1,951 | 455 | 73,603 |

Each direct dependency goes from one preparation or productive commit to an event exactly one version higher. The available record comparison authenticates the peer identity, native slot, originating address and load. Following these links gives a finite strict partial order. A pair is incomparable when neither event's recorded output contributed, directly or through further reads, to the other's snapshot. Observer 0's own preparation and 16 successive commits form a chain. Version measures journal succession. Questions about physical proper time, distances and event density need corresponding calibrated records. [Versioned repair kernel](../../engine.py) · [OPH order and volume hypotheses](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1726)

The receiver at central slot zero independently reconstructs 2,031 events through its own version 16. The two pasts share 1,811 events. All 5,433 direct dependencies of those shared events agree in both reconstructions. The Level 202 release stores the central observer's first receipts. The supplying journals and the neighbour's perspective are replayed from reciprocal primary readings, enrollment and the v3 previous-version rule. The program checks the literal transfers against a second calculation using enrolled distances and first-slot tie breaking. For observer 0, the load, ingress and version agree for all 344 archived entries through the tip. [Released central journal](../../runs/level202-r3000/level202-central.json) · [Reconstruction code](observer_past.py)

Read the complete finite order from the [compressed JSON](observer-past-order.json.gz). Each entry of `events_owner_offset_and_version` is an observer address offset and local version. Add `key_offset_base` to the offset for the native address. Each pair in `covers_earlier_later_indices` gives earlier and later zero-based indexes into the event array. Transitive closure recovers all strict comparisons. The audit receipt also includes the complete small version-4 past and its central closed interval in a directly plottable format.

![Direct dependencies through version four and event populations in the past of version sixteen](observer-past.png)

## Which flat geometries fit the order?

The 19 events between the central preparation and version four exclude a flat spacetime with one spatial dimension. Four version-one records are mutually incomparable. Three subsequent records each draw on exactly two of those four, pairing the central record with a different neighbour each time. On a line, the past cone of a single event must select a contiguous segment of a spacelike antichain sorted by its light-cone coordinate \(t+x\). The three observed pairs would require the central event to have three immediate neighbours in one linear ordering.

An explicit flat 2+1 representation fits the entire interval. Integer coordinates reproduce all 81 strictly ordered and 90 incomparable pairs. Appending a zero spatial coordinate gives a flat 3+1 representation of the same records. The coordinates were chosen to test existence. Calibrated proper lengths, clock durations and event densities enter a physical continuum interpretation separately. [Exact coordinates and audit](order-geometry.json) · [Finite causal-set theorem](../../../../../Lean/ObserverPatchHolography/Provenance/CausalInterval.lean)

A genuinely nonplanar placement also preserves all 171 comparisons. Give every event of the lowest-offset first-version neighbour a common depth \(h\), holding the other chart coordinates fixed. For a pair with exactly one moved endpoint, the squared Lorentz interval decreases by \(h^2\). The smallest positive interval among those pairs was 4,311. Every depth with \(h^2<4311\) preserves the strict order. At the example value \(h=40\), the four first-version stations span three spatial dimensions and the assigned range to that neighbour increases from 75 to 85 chart units. Both ranges are predictions of supplied placements. Discriminating between them requires another quantity in the settled history. [Nonplanar placement check](order_geometry.py)

Can the same order distinguish motion relative to fixed landmarks? Two further placements start observer 0 at the same event with all landmarks at identical fixed positions. In one, observer 0 stays at rest. In the other, its trajectory approaches the landmarks' plane, crosses it at version two, and recedes. Even the central proper duration assigned to each step agrees exactly, since \(101^2-20^2=99^2\). Both placements reproduce all 171 order comparisons. A measured change in the relative bearings or ranges of persistent sources could distinguish their predictions. [Trajectories, ranges and all-pair checks](order-geometry.json)

The separate [test of withheld radar tours](../../openwave/row_28/waist_test/README.md#predicting-a-withheld-route-on-level-202) uses the central receiver's tagged exchanges and clock readings. Its missed predictions concern identifying those specific durations with prompt reciprocal propagation. The order test uses only which productive records supplied later records.

## A fifth landmark distinguishes the two fixed ranges

We extended each placement to the authenticated past of observer 0’s sixteenth update. We held the stations at their previously assigned positions and kept the original convention of 100 chart time units per journal version. We looked for comparisons where the two placements predict different outcomes before checking the recorded dependencies. Only one other station, offset 1597150790, distinguishes the ranges this way. In 27 event pairs separated by two journal versions, neither event supplied a reading to the other, even indirectly. These comparisons test the same geometric threshold. [Reproducible order comparison](../../spacetime/range_order.py) · [All predictions and archived order digest](../../spacetime/range-order.json)

We also measured the first subsequent record at each station that depended on a particular record of its counterpart. Between the target and the fifth landmark the first contribution came three journal versions later on every observed crossing, 12 in one direction and 13 in the other. Between observer 0 and the target the lag was one version on all 31 observed crossings. Six further source events on the former pair and two on the latter had no observed receipt before the tip. These are properties of the recorded comparisons themselves. They require no positions, light speed or metric.

The fifth landmark has assigned position \((-70,134,0)\), and the target has position \((75,0,h)\). At unit chart speed the two-version cone reaches 200 units. The squared separation is \(145^2+134^2+h^2=38{,}981+h^2\). At \(h=0\) the separation falls inside the cone. At \(h=40\) it falls outside. Interpreting the 27 incomparable pairs as outside this cone therefore requires \(h^2>1{,}019\), or a range to observer 0 above 81.51 chart units. This bound depends on the fifth landmark’s position and the assumed relation between journal versions and light cones.

| Comparisons outside the original fit | Pairs | Correct at 75 | Correct at 85 |
|---|---:|---:|---:|
| Observer 0 and its three nearest landmarks | 1,989 | 1,989 | 1,989 |
| Those four stations plus the fifth landmark | 3,055 | 3,028 | 3,055 |
| All nine stations with previously assigned positions | 9,559 | 9,173 | 9,200 |

**Landmark-position control.** Moving just the fifth landmark four chart units to \((-74,134,0)\) lets the planar, 75-unit placement reproduce the original 171 comparisons and all 3,055 held-out five-station comparisons. The full nine-station history has a further obstruction. Station 1597151117 at version zero contributed to station 1597151115 at version two. The first station at version two did not contribute to the second at version four. A stationary pair with a common constant duration per version would give the same cone relation both times, even allowing a fixed offset for each station’s clock. Actual record dependence alone supplies no physical flight time.

| Independent check on the named landmarks | Finding |
|---|---|
| Native receipts and clocks | Ten new origin readings entered observer 0 through the target in its first four updates. The target’s native clocked booking was with a third station. A 100-unit chart duration admits flight of 75 plus delay of 25, or flight of 85 plus delay of 15. Either placement has nonnegative, fixed per-link waits for every direct transfer in this interval. [Native record audit](../../spacetime/range-native.json) |
| Added clocked echoes | A fixed landmark’s direct echo appears to favour 75. The tour through the two fixed landmarks independently tests this prompt ruler. Its predicted upper bound is 3.844 pulses, below the observed lower bound of 3.850 at simultaneous 99% coverage on the declared instrument. Allowing a separate reciprocal delay per leg reproduces all nine route readings at either range. They share two clock timestamps. [Echo test](../../spacetime/range-echo.json) |
| Three native port directions | Treating one port angle as a sky angle gives a range of 84.64. The same assignment gives 116.565° between the two fixed landmarks, where both placements require 119.378°. An independent reading of the target’s elevation above their plane would predict 0° at 75 and 28.072° at 85. This angular test requires no conversion to metres. [Bearing predictions and fixed-pair control](../../spacetime/range-bearing.json) |

The original two placements thus make distinguishable predictions on an actual observer history. An observer-specific physical range would additionally require an independently measured landmark geometry and propagation time, or calibrated directional field readings of the same target. A receiver-side identification of first arrival, separately timestamped from booking or forwarding, would test whether the clocked tag service measures flight time. All such instruments must record the readings used to establish their own calibration.

### Did observer 0 measure the target’s elevation?

**The target has a distinctive arrival pattern. Its elevation remains unresolved.** In the certified Level 202 window, two receivers recorded the home reference at version 14 and both fixed landmarks at version 13. The same target reached one receiver at version 13 and the other at version 15. Each receiver read all four reports through one local ingress. These two receivers belong to a set of 165 held out from the first 130. Their records are replayed from reciprocal repairs. Observer 0’s own 344 first receipts through version 16 agree with the release. Comparing the receivers reveals a difference specific to the target. A conversion of that difference to an angle requires a separately validated propagation model. [Receiver comparisons and raw four-report witness](../../spacetime/elevation-array.json)

**Resolution test.** We held the eight receiver positions fixed in both charts and used 24 first receipts from the centre and the two fixed sources to fit a common time per chart unit, source epochs and receiver clock offsets. One target receipt at observer 0 supplies its arrival reference. We withheld target readings at the other seven receivers. The largest difference between the two charts’ predictions is 0.0945 journal versions. If arrivals are rounded to the nearest version, both charts predict every held-out version correctly. At the fifth landmark the forecasts are 2.796 and 2.703. The recorded version is 3. This is a sensitivity test with assigned receiver positions. The physical meaning of fractional versions and the rounding convention are assumptions of the test. [Predictions at all seven receivers](../../spacetime/elevation-resolution.json)

**Direct material measurement.** The target and both references supplied a sharp load of one to observer 0 at version one on three distinct ingresses. The target’s material comparison was booked to another station. On those fixed grants, varying all 157 target pulse preparations across 24 analyzers preserves observer 0’s local material record and all inputs to its certified sharp journal through version 3,000. A fresh matched detector control does respond at the station with the booking. The two target pulses gave 24,819 and 46,111 clicks in 65,536 preparations per arm. This establishes material sensitivity at that station. The central observer has no directional material outcome for this target. [Native instrument audit and matched control](../../spacetime/elevation-field.json)

**Check on the central clock.** An independent estimator recovers 0° and 28.072° from prompt direct and transverse optical times in the two supplied control geometries. When the three direct echoes share duration \(T\) and their transverse tours share duration \(L\), three possible Euclidean bearings require \(L/T\le 1+\sqrt{3}/2=1.86603\). The added central hand, retaining the shared launch reading, gives a joint 99% lower bound of 1.91853. Thus the recorded tag-return durations fail the prompt flat optical interpretation before either elevation can be inferred. [Clocked test, derivation and optical controls](../../spacetime/elevation-tours.json)

For a new matched preparation the first calibration is whether changing the named source changes a phase or directional response actually recorded at observer 0. The same instrument must register the two reference sources and pass a held-out check of its directional response. The current held-stock instrument selects station 1597151107 from the target’s address before the ballot. Changing the seed can change who wins a booking, but obtaining a direct material measurement at observer 0 on this baseline requires a different readout. [Terminal route selection](../../coupled/coupled_run.cpp#L176)

The radial follow-up compares the same sources from two receiving histories. Seven different lags enter a single update through one final seam, and moving the receiver changes the measured lags predictably. Separate route and field controls test what could make this an observer-specific spatial radius. [Radial measurements and field signature](../../spacetime/README.md#an-observer-as-the-origin-of-radial-depth)

The following commands run from the RER checkout. Set `MATERIAL` to the released Level 202 material directory and `TABLES` to the pinned native detector table used in the photon tests. [Native detector replay](../photon/README.md)

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.spacetime.range_order --verify
python3 -B -m model.candidate_laws.reciprocal_seam.spacetime.range_native "$MATERIAL" --verify
python3 -B -m model.candidate_laws.reciprocal_seam.spacetime.range_echo --verify
python3 -B -m model.candidate_laws.reciprocal_seam.spacetime.range_bearing --verify
python3 -B -m model.candidate_laws.reciprocal_seam.spacetime.elevation_array "$MATERIAL" --verify
python3 -B -m model.candidate_laws.reciprocal_seam.spacetime.elevation_resolution "$MATERIAL" --verify
python3 -B -m model.candidate_laws.reciprocal_seam.spacetime.elevation_field "$MATERIAL" "$TABLES" --verify
python3 -B -m model.candidate_laws.reciprocal_seam.spacetime.elevation_tours --verify
```

## Reproduce the original interval

Reproduce from the RER repository root with the released radius-3,000 slice's material directory. The program checks the SHA-256 digests of the material and central journal before replay.

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.observer_tests.causality.observer_past "$MATERIAL" --verify
python3 -B -m model.candidate_laws.reciprocal_seam.observer_tests.causality.order_geometry --verify
python3 -B -m model.candidate_laws.reciprocal_seam.observer_tests.causality.plot_observer_past
```

