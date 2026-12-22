# What Folio establishes

[Specification](SPEC.md) · [Measured records](measurements.json) · [Reader](readings.py) · [Geometry and open premises](GEOMETRY.md)

The [OpenWave comparisons](openwave/README.md) give one local Partial
for following a moving surplus to absorption. Ten other readings
remain open. The comparisons use additional 20-home and 80-home
preparations of the same service.

* **What survives a transfer?** The [second detector](openwave/MEMORY.md)
  finds 6,594 repeated names in 79,092 pairs against 6,591 expected
  from fresh draws. Swapping two round trips in 90 histories preserves
  all later readings. The journal retains the order.
* **What can be predicted from the payments?** A [mean relation](openwave/BALANCES.md)
  connects the final differences between neighbouring payment counts
  to activity and sender balances. An initial 3.17-standard-error
  discrepancy falls within one standard error on 512 fresh launches.
  [Two independent clock readings](openwave/LOSS.md) estimate a
  comparison cost. Its identification with physical work remains open.

The geometry comparisons below cover the four prepared level 1 spheres
of Folio Coincidence. They assign no OpenWave grades. The final law
remains open.

|Question|Evidence|Limit|
|---|---|---|
|1 · Repair and memory|A payment conserves total balance. The [settlement argument](SPEC.md#settlement-and-dependence-on-order) applies to finite connected graphs with independent draws. All four executions settle.|The priority uses global eligibility. The classical journal has no fixed size bound.|
|1 · Changing the order|The [two-order control](test_candidate.py) on a complete 20-home sphere matches the local answers and paid destinations.|The incident versions differ. Full histories need not agree across schedules.|
|2a · One observer's clock|Between two readings at home 0, all allowed alignments of the reports give a positive mean tick difference in each of the three gradient preparations.|The symmetric control permits either sign. Different local traffic can change individual readings.|
|2b · Shared records|Homes 0 and 79 receive identical reports. The reader checks the two copies of each payment and both local version lines.|These are two recipients of one history. They compare after delivery.|
|2b · Spatial reconstruction|Two projected distances grow on the three gradients for every admitted alignment. Counting visits alone gives overlapping bounds.|The preparations, contact geometry, choice of counters and length unit are supplied. A network with changing waits also fits.|
|2b · Gravity and particles|[Four directional comparisons](GEOMETRY.md#four-directions) would determine the cross term of a specified local metric.|Physical returns, independently weighed stress, fixed-volume entropy response, free motion and particle identity remain open. No quantum instrument or gauge forcing follows from these classical readings.|

## A clock comparison independent of the unknown alignment

Observer 0 uses tab 6. At the first clearing before either marked tab pays, start its fourth hand at zero. It gains one tick when the fourth answer on the **first attempt** of a visit is yes. Identify the sends ending the visits at ticks 12 and 24. At other homes use the **first** answer in the same way. Compare the elapsed ticks at tab 9 minus those at tab 5 across homes 1 through 79. The reflected opening uses the orientation in the [preparation table](SPEC.md#preparations).

A cut is a set of completed events containing every predecessor of each included event. At each of the two sends include the opening, the send and its past. Exclude its strict future. Permit all other events consistent with this order. Require the first cut to be contained in the second. The timing convention allows more alignments than a fixed schedule would. The bounds below are the exact smallest and largest **total** tick differences over these alignments. Divide both endpoints by 79 for the difference of means.

|Stream|Recorded attempts|Payments|Visits at 0:6 through opening, 12, 24|Total extra ticks on 9|Remote sends with zero intervening ticks at 0:6|
|---|---:|---:|---|---:|---:|
|20270711|3,329,515|176,060|152, 168, 196|[735, 906]|1,848 of 4,997|
|20270712|3,095,165|170,778|128, 155, 177|[423, 598]|156 of 2,753|
|20270713|470,178|100,673|0, 14, 27|[−177, 155]|9 of 1,167|
|20270714|1,198,211|131,302|89, 124, 152|[243, 388]|2,055 of 2,852|

**How the bounds are obtained.** Each optional tick contributes +1 or −1 at an endpoint. Inclusion requires all earlier ticks on that directed path. Inclusion at 12 also requires inclusion at 24. The reader carries these requirements through the local orders, including sends with zero weight. A positive tick and omission of one of its required negative ticks are incompatible. Join such pairs in a bipartite graph. The minimum number of positive ticks forgone plus negative ticks accepted is its minimum vertex cover size, equal to the maximum matching size. Including the chosen positive ticks and all their predecessors attains the optimum. Reverse every weight for the lower bound. [An exhaustive small-order check](test_readings.py) tests the matching calculation.

**Why timing every transfer fails.** The last column counts remote sends on 5 and 9 that have both a 0:6 ancestor and a 0:6 descendant in the chosen interval. For each such send take the latest such ancestor and earliest such descendant. Many pairs show no tick difference. An exact reading of this hand as all elapsed time would give zero time for a path out and back. That rules out assigning positive travel time to every such path under this clock convention. Timing within a tick or timing a separately resolved signal requires another comparison.

## Two projected distances and a control

[The distance reader](distance.py) uses the same reports and the same endpoints. It compares tab 5 to tab 9, first from opening to 12 and then from 12 to 24. Y counts words with both first answers ready. W counts every word. Both include the successful word and share data. The control counts one per visit. Entries are outward bounds in the chosen reference units.

|Stream|Y first|Y second|W first|W second|Visit control first|Visit control second|
|---|---:|---:|---:|---:|---:|---:|
|20270711|5.034–5.154|5.456–5.569|9.077–9.405|10.863–11.094|2.779–2.839|2.792–2.845|
|20270712|5.289–5.343|5.733–5.906|10.213–10.352|12.056–12.435|2.814–2.837|2.796–2.864|
|20270713|2.822–2.939|2.921–3.177|2.925–3.051|3.205–3.492|2.726–2.832|2.698–2.936|
|20270714|4.705–4.759|5.255–5.529|8.049–8.159|10.203–10.764|2.818–2.845|2.752–2.879|

The bounds include uncertainty in event alignment on the four recorded histories. They are not sampling confidence intervals. The distance calculation admits extra combinations of local endpoints, so overlap is inconclusive. The W distance grows even in the symmetric control. Growth of this quantity alone cannot diagnose curvature.

## Reproduction and scope

These comparisons are retrospective readings of four completed preparations. They do not constitute blind predictions of another history. The [replay](replay.py) runs the entire law, requires agreement of the two deliveries and checks both the complete page digest and all entries of the [measurement file](measurements.json). The [distance witnesses](bounds.json) contain only trial increments and multipliers. Measured counts are recovered from the delivered pages in every replay. The commands are in the [candidate guide](README.md#try-one-observer).

The level 1 seam SHA-256 is `52825a1e46714d3487d4411c20d5ac879750db0ccea164e71f0ad7c7b7576f71`. The SHA-256 of `measurements.json` is `79a0fcf5b256524a304046a5494d4d3d007340b58a1e128350abcc2bf542364e`.
