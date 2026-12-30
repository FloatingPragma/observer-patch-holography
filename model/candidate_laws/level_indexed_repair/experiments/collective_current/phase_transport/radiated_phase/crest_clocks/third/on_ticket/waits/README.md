# Can the same delay correction calibrate two laboratories?

**A common conversion from work length to travel time plus a common mean relay wait fails. Giving the guide its own mean wait fits all eight trip totals for every travel conversion allowed by the short train.** Even an accurate forecast of the longer durations leaves the travel speed undetermined. [Exact reader](read.py) · [Four timed payments](../phase_window/FOUR.md) · [Original clock comparison](../README.md)

### 2b · Count the waits inside one clock period

Use the short prompt train. F is 62737, R is 62742 and B is 62832. Count F periods. The [earlier comparison](../phase_window/FOUR.md) established that the two tagged directions and two additional F–B payments fit strictly inside one period in total. The [96-grant work purchases](../phase_window/purchases.json.gz) give total length K = 2(√(193/288) + √(2/3)). Suppose the same positive time per unit work length g applies on each of the four legs.

There are **three disjoint waits** in that budget. R hears F at entry 50 and dispatches the reply at 52, with another receipt at 51. F hears the reply at 53 and issues to B at 54. B hears F at 54 and issues back at 55. Define s as the average duration of these three intervals. R's ninth tick is after 9 plus the time of the outward request, by the [two-request bound](../README.md#exactly-which-travel-times-fit). F has the last return before its tenth tick. Thus

    gK + 3s < 1.

The first wait can include processing another payment. Using only R's entry 51 to 52 makes the same upper bound valid for the shorter definition. The inequality follows from the dates without equating any of the waits.

### The four-leg travel budget is sharp

Write x and y for the two tagged durations and u and v for the F–B leg durations. All are positive. The [checks](read.py) pin both wait settings on one unmarked timeline per short train. The phases below, in thirty-seconds of an F period, give strictly ordered anchors in all 17 books on each window. Use 0 for F ticks. At tick 9 insert the four buyer events as shown.

| Event | Reference phase × 32 | Replacement phase |
|---|---:|---|
| Tagged request leaves F | 12 | δ |
| R tick | 16 | x + δ |
| Prompt reply leaves R | 20 | x + 2δ |
| Longer-wait reply leaves R | 22 | x + 4δ |
| Prompt reply reaches F | 24 | x + y + 2δ |
| F issues to B | 25 | x + y + 3δ |
| Longer-wait reply reaches F | 26 | x + y + 4δ |
| B receives | 27 | x + y + u + 3δ |
| B issues | 28 | x + y + u + 4δ |
| F receives from B | 29 | x + y + u + v + 4δ |

For **every** x + y + u + v < 1 choose δ positive, smaller than y/2, u and one quarter of the remaining budget. The phases stay strictly ordered. Interpolate increasingly through them in each period. All journal orders survive, both clocks stay uniform and all four durations have the desired values. In particular the short train allows the full interval 0 < g < 1/K for these legs, with other payments left free. The upper end is about 0.305789 F periods per unit work length.

### Transfer to observer 1950

On [eight guided trips](../../../../../../../particle_identification/photon/three_flights/pilot/radar/source/retained/common_clock/README.md), 1950 reads t = 19, 20, 23 or 24 pilot intervals from launch to first return. Each trip has 2t signed transfers, hence m = 2t − 1 intermediate relay intervals. L is the sum of the measured work lengths on the same route. With 1950's pilot period r times F's, the two endpoint readings imply elapsed time greater than r(t−1). This allows both unknown phases. No nearest-mark convention is needed.

If the guide's mean wait also equals s, elapsed time is gL + ms. Under the train budget this is strictly below max(L/K, m/3). The reader checks **L/K < m/3 on every trip** by rational square-root enclosures. On a 24-mark trip, the common-mean hypothesis requires **r < 47/69**, about 0.681. A small adjustment around equal periods cannot suffice. At equal periods each guide's actual mean must exceed 0.231 F period and exceed the train mean by a factor greater than 54/37. Indeed L < (t−1)K, so its total waiting time exceeds (t−1)(1−gK), which exceeds 3(t−1)s.

**Control with a separate guide wait.** Set r = 1. For each g in the allowed interval choose the guide mean from the single 19-mark trip through 1603 with setting 2/1. Divide 19 − gL by its 37 relay intervals. The same mean predicts the seven other elapsed counts to within **5/37 of a period**. The residual is affine in g, so the reader checks both limiting endpoints. This is a fit to trip totals. The individual guide relay intervals remain unmeasured. No unique conversion, photon speed or coupling follows.

**What would discriminate?** At equal pilot periods, independently bracket the sum of reception-to-next-issue times on the 48-transfer trip through 189. Both preparations require over 11.05 periods of waiting under the common travel conversion. A smaller upper bound would reject it even allowing different guide and train waits. An independent comparison of the two pilot periods is also needed.

Run `python3 -IBS read.py`. It uses the [paired purchases and trip reader](../phase_window/scale.py) and the [time-order checker](../chronology.py).
