# What does a separately prepared stock do when the source changes?

On the complete 80-home level-one sphere, raising the source from vacant to double changes where an independently prepared double releases a unit in 205 of 6,320 placements. In 29 of those placements the source and body have no common gateway connecting them directly. A separately prepared single takes zero strict transfers. These are finite records of the sharp inventory service. [Native observations](body-panels.npz) · [Measured counts](result.json)

## Preparation and local measurement

Choose different homes for the source and body before the service starts. Set the source to 0 or 2 and the body independently to 0, 1 or 2. Run all six preparations for every ordered placement. Other homes retain their published stocks. Both source arms use the same enrolled ports, ballots and terminal instruments. A second cohort takes the lowest-address home at maximum recorded lag from the source as counter and excludes it from the body placements. The center and counter carry 0 and 2 in one arm and 2 and 0 in the other. The total is equal across these two arms for each fixed body preparation. The untreated sphere uses seed 2026120113. [Native preparation interface](../../../experiments/neutral_current/native_preparation.py) · [Sphere and origin journal](../../../v3/runs/level1-seed2026120113.npz)

The body observer and its three neighbors keep their native 48-byte records. At each gateway the two endpoints record both pre-service loads, in opposite order, and the decision. A mutually enrolled double and vacancy settle to singles. Their seals identify the reciprocal ports that formed the pair. For a prepared double the body ledger therefore identifies the neighbor that received one unit, or records that both units stayed home. For a prepared vacancy it identifies the donor, or records an empty home. An original single has no eligible transfer. A home label identifies the preparation. Inventory units carry no further identity. [Acquisition](experiment.py) · [Independent sharp replay and reader](measure.py)

For each fixed placement compare the two recorded partners. If a body took no strict service, use the body home for that arm's endpoint when computing its range. Each range is the first-arrival lag of the published origin journal. The reader verifies all 6,400 lags as shortest distances on the mutually enrolled graph. One strict transfer crosses exactly one such gateway. A change at range four concerns a different local outcome four hops from the preparation. It does not record four hops of one body's travel.

| Source protocol and body | Silent in both | Same partner | Strict only with center 0 | Strict only with center 2 | Different partners | Changed beyond one hop from every switched home |
|---|---:|---:|---:|---:|---:|---:|
| Single source, double | 3,910 | 2,205 | 170 | 0 | 35 | 29 |
| Single source, original single | 6,320 | 0 | 0 | 0 | 0 | 0 |
| Single source, vacancy | 4,132 | 1,987 | 0 | 176 | 25 | 25 |
| Fixed total, double | 3,746 | 2,120 | 170 | 128 | 76 | 44 |
| Fixed total, original single | 6,240 | 0 | 0 | 0 | 0 | 0 |
| Fixed total, vacancy | 3,969 | 1,884 | 167 | 176 | 44 | 51 |

With one switched source, the endpoint of every changed double is farther from the double source than from the vacant one at the same address. The difference is one hop in 170 placements and two in 35. The corresponding vacant-body donor is closer in 200 placements and at equal range in one. For example, a double at home 15 releases one unit to home 13 when source 8 is vacant. The body records 18 at that gateway and its neighbor records 24, the reciprocal strict words. With source 8 double the body sees a single neighbor there and keeps both units. The initial separation is four enrolled hops.

The fixed-total cohort has 5,848 placements beyond one hop from both switched homes. Among all 374 changed double placements, the endpoint moves farther from the center across arms in 363, stays at equal range in ten and moves closer in one. In the last case, the center is 44, the counter is 8 and the body is 15. The first arm leaves both units at home. In the second one unit reaches 13, reducing its range from the center from ten to nine and from the counter from four to three. A center-only radial sign fails under this redistribution. The receipt gives the joint changes relative to both ends, including the 44 remote double responses. [Fixed-total native observations](redistribution-panels.npz) · [Counts by separation and direction](result.json)

The terminal apparatus books a sibling route after settlement. Its outbound and round-trip exposures and four hand bits agree in both arms of every matched appointment. With one source there are 460 such double, 1,410 single and 231 vacancy appointments. With fixed total the counts are 447, 1,390 and 222. The deposited statuses include bookings granted in just one arm. The body provides no pair of hand readings bracketing its primary transfer. The differing responses of the three sharp preparations exclude a common nonzero fall in this readout. Converting these events to acceleration would require a surviving body with repeated location and elapsed-time readings. Source mass and a gravitational coupling require an independent normalization. A separate comparison interrogates a single stock's weak state through the same contact sequence. [Source-conditioned probe tomography](phase_probe.md)

## Replay and controls

The two cohorts contain 37,920 and 37,440 native preparations. At the body's published load all 25,120 full-sphere runs reproduce the respective arms of the exterior-source controls byte for byte. The independent Python primary sweep reconstructs the load seals, formation ports and three service words at all 80 homes, including abstentions. Their complete stream reproduces the corresponding C++ digest. In the stored panels the reader also checks each booked body's terminal delivery and the held partner's readout. For one switched source every nonempty difference between the two strict matchings forms a simple path touching the source. Its two ends each gain one unit, and the other homes have equal settled loads across arms. An empty path leaves the entire increment at the source. Reversing the primary contact order as a comparison calculation changes 1,186 single-arm double fates in the first cohort and 1,251 in the fixed-total cohort. [Exterior controls](../exterior-source-observations.npz) · [Path, screening and probe orientation](sharp_response.md) · [Finite service theorems](../../../../../../Lean/Geometry/ReciprocalSeamFreeProbe.lean)

Run the deposit checks and focused tests from the repository root.

```sh
python3 -B -O -m model.candidate_laws.reciprocal_seam.openwave.row_26.free_probe.measure
python3 -B -m unittest model.candidate_laws.reciprocal_seam.openwave.row_26.free_probe.test_free_body_measurement
```

For an independent native regeneration, pass the production table to both runs. These compare every stored local byte and the digest of every full-sphere record in stream order. The production table is generated by the [coupled producer](../../../coupled/make_tables.py).

```sh
python3 -B -O -m model.candidate_laws.reciprocal_seam.openwave.row_26.free_probe.experiment --tables /path/to/tables.bin
python3 -B -O -m model.candidate_laws.reciprocal_seam.openwave.row_26.free_probe.experiment --tables /path/to/tables.bin --balanced
```

In both archives `rows` indexes source, body in ascending address order with the switched homes removed, center arm (0 then 2), body load (0, 1, 2), station (body then three neighbors in native port order), and byte. The `body_panel` reader accepts actual addresses. In the fixed-total cohort supply the counter from `counter_sites(references())[source]`. For example, the following prints both observers' contact words for the four-hop case.

```python
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_26.free_probe.experiment import (
    PANELS, body_panel, references,
)

back = references()["reverse"][15, 0]
with np.load(PANELS, allow_pickle=False) as archive:
    rows = archive["rows"]
    for source_load in (0, 2):
        body, peer, *_ = body_panel(rows, 8, 15, source_load, 2)
        print(int(body[4]), int(peer[4 + back]))
```
