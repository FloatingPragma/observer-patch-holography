# Can the other workers read six clocks with all six books missing?

**Level-indexed repair v0.1 · 1, 2a and 2b · bounded Level 202, seed 1477.** The final law remains open. Yes for the chosen return intervals, with one extra three-valued reading at 21. Across 1,629 intervals the reconstructed changes agreed with all 4,009 available separate registrations. This uses a larger panel than several tempting alternatives that failed.

[Turn test](TURNS.md) · [Exact calculation](turns.py) · [Underlying releases](../../../source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/race/rotation/THREE.md) · [Matched copies](../../../source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/race/rotation/JOINT.md)

## 1 · What is supplied

Release one unit. Compare two cuts ending on deliveries at the **same** worker. In the scored books this worker is 3, 21 or 65. The apparatus picks consecutive receipts from the matched payments and supplies their two panels. The estimator gets no addresses of launch or receipt, interval numbers, route, registered marks or simulator dates. It gets an enrolled contact chart. The first experiment uses the 161 occupied sites of A. The second uses the 125 sites in the matched roster. The chart must include every payer in the interval. Its membership is supplied. No claim is made for concurrent grants or unknown contacts.

Withhold 0, 8, 36, 38, 42 and 92. At the other workers retain first and last issue doors since release, or silence, at each cut. At 21 retain also the number of completed turns since release modulo three. This takes a counter that advances on every third issue. The two doors already tell how many issues remain after the last complete turn. Together the readings give 21's issue count modulo nine. Since the endpoints coincide, the issue and receipt counts at each worker agree over the interval.

## 2a · Why the extra reading suffices

For each cost use the [three settings](POOLED.md) at a worker. Their difference between the two cuts is zero or one of six ordered differences. At a previously silent worker use the position before the first payment as the starting setting. This leaves $7^6=117{,}649$ possible joint changes at the six hidden workers. A single enumeration serves every interval on that chart.

For a return the two endpoint potentials cancel. The combined setting change must therefore be an integer for unit cost. Subtract the visible workers' contribution modulo one to look up all possible hidden changes. On **each** chart the enumeration gives 95,697 different remainders. Within a remainder class, any two distinct entries differ by six or twelve in their unit contribution. Their contributions for the cost counting only issues at 21 differ by exactly half as much, with the same sign. The [integer check](turns.py) compares every pair in every class. For example, the zero class has contributions $(-6,-3),(0,0),(6,3)$ in the two units. The three neighbours of 21 are precisely 8, 36 and 38. One full turn at 21 with a reply along each contact can hide six transfers from the other settings.

Three or six issues at 21 are distinct from zero modulo nine. Thus the extra reading selects exactly one compatible change whenever the data come from such a flight. Using that same choice with six other costs, each counting issues at one reporter, gives the six credit differences. Reversing the arguments negates every count. The enumeration proves sufficiency on these charts. An algebraic alternative need not be a realizable flight.

## 2b · Comparison against independent registrations

At each endpoint subtract the reporter's opening credit from the carried mark and clip below at zero. News from the opening can be stale. On one isolated chain each new receipt at a reporter reaches all later receivers on that chain. The experiment registers one pair at a time on matched copies. Sharing the same paths across registrations gives exact checks with dependent observations.

| Archive | Launches | Gaps | Several fits before the extra reading | Three fits | Registered changes checked |
|---|---:|---:|---:|---:|---:|
| Six reporters | 69 | 476 | 461 | 219 | 2,856 |
| 8 alone | 165 | 1,153 | 1,118 | 543 | 1,153 |

The [replay](turns.py) checks every transfer count and all six increments in both directions against signed books. It also checks the registered changes in the table. These are retrospective tests. A clock conversion still needs an independent timing comparison. The counts give neither a physical period nor an energy scale. For a common microscopic and macroscopic interpretation the two descriptions must give the same reading of the same instrument wherever both apply. Here the tested predictions concern ticket and receipt counts alone.

## How smaller panels failed

**Fifteen workers.** The [first test](TRANSFER.md) added thirteen ratios to the [ten price sums](PRICES.md) on 165 matched launches. A ratio $r$ from two gaps with directed ticket multiplicities $p,q$ gives one linear constraint $(q-rp)\cdot c=0$ on a fixed price table $c$. The ten groups and all 990 gaps together have rank 23. Thus at least thirteen more independent linear comparisons are necessary to identify those prices on this span. With fewer, perturb a strictly positive solution a small distance in a direction that keeps the comparisons fixed and changes at least one requested cost. The claim concerns linear price constraints after one normalization.

The [elimination](transfer.py) uses the issue count and six versions adding one at a specified reporter. Each instrument uses its measured first gap at 21 to normalize the prices. A row using doors 0, 1 and 2 with multiplicities $a,b,c$ has coefficients $(a-b,b-c)$ on the first two settings when the third is zero. The fifteen workers retain rank 23. All thirteen added comparisons are independent for each instrument. The fitted sums agree on all 990 gaps, including the calibration data. The detector for a further gap receives only changes of the selected settings. If its row is outside the projected span it abstains. A row can lie inside the projected span even when the complete ticket vector lies outside.

The separate six-reporter panel had 414 first and second gaps. Of these, 122 had directed counts absent from the matched gap list. Two fell outside the calibrated span without warning. On launcher 92 at 65 in A and C the prediction was 26 transfers and one new credit at 92. The actual readings were 38 and two. Both errors were on the same path.

**Sixteen workers.** [Adding 94](LATER.md) rejects both failed cases before refitting. Calibrating on the A gap itself then fits the 414 gaps, including its repeated path in C. On the 62 later gaps the [test](later.py) abstains 36 times. The 26 answers include 22 wrong lengths and 108 wrong individual counter increments. Five distinct setting changes admit different answers. At 65, launches 40 and 63 give the same changes on the third gap with lengths four and eight. Even all recorded workers outside the three receivers and six reporters miss a distinction at 21. On launcher 10's first gap and 119's second gap, length two, different reporters advance.

**Twenty-four workers.** The [wider selection](FURTHER.md) keeps the full rank 37 of the 476 gaps, by construction. On the [163 later matched gaps](further.py), 83 lie outside that span. There was one abstention, 82 wrong lengths and two wrong changes at 8. The full chart with all reporters present gave both counts on every gap. This failure motivated the separate missing-turn calculation above. The score for the larger instrument includes the very examples that revealed these failures.

Run `python -IBS transfer.py`, `python -IBS later.py`, `python -IBS further.py` and `python -IBS turns.py` here. Each check pins the decompressed inputs by SHA-256. The linked upstream experiments give the native replay commands.
