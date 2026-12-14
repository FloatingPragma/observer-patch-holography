# How many comparisons fit in the Level 202 slice?

**Observer 0 has 13,953 certified entries and 13,952 elapsed intervals. One round of dependencies reaching all six peers and returning fits. Two would exceed the certified history.** The three nearby suppliers alone allow 6,976 successive rounds under the same optimistic counting rule.

[Numbers and hashes](window.json) · [Calculation](window.py) · [Checks](window_test.py) · [Seven histories](ranges.md) · [Shared time](../row_27/common_time.md)

## 2a · What observer 0 recorded

Use the radius 13,952 [shared primary](receipts/level202-r13952/manifest.json), release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The [central receipt](receipts/level202-r13952/level202-central.json) gives 284,099,809 origins. Many arrive in the same commit. Each report carries an initial reading. It gives no later update on the motion of that origin. The prefix ends before the first reachable halo and has no closure seal. The calculation checks the five linked JSON receipts by hash and uses the [verified journal comparison](ranges.json) for the 49 direct thresholds.

Under the [declared c6 convention](../../../reciprocal_seam/CLOCKS.md) each interval after the home entry uses one Planck time, 5.391247(60) × 10⁻⁴⁴ s ([NIST CODATA 2022, Table XXXIII, p. 45](https://physics.nist.gov/cuu/pdf/JPCRD2022CODATA.pdf#page=45)). This conversion applies to each named clock. Its uncertainty scales with the interval count. The journals supply no independent calibration in seconds.

| Reading | Intervals | Conditional seconds |
|---|---:|---:|
| Observer 0 from home | 13,952 | 7.52187 × 10⁻⁴⁰ |
| All seven able to bracket each other | 2,781 | 1.49931 × 10⁻⁴⁰ |
| Shortest full dependency round at 0 | 7,458 | 4.02079 × 10⁻⁴⁰ |

## 2b · How far the comparisons reach

For receiver i let Hᵢ be its last certified index and Dᵢⱼ the reciprocal first-receipt threshold. The [dependency rule](ranges.md#the-full-dependency-order-on-seven-histories) permits i(s) to precede j(t) exactly when t−s≥Dᵢⱼ for distinct holders. At index n every peer can bracket every other event when n≥max Dᵢⱼ and n≤minᵢ(Hᵢ−maxⱼ Dᵢⱼ). This reproduces [3,729 through 6,510](../row_27/common_time.md), 2,782 index values. A common truncation at 7,458 would leave just the midpoint 3,729.

For a round starting at c(s), each selected peer i can relay at any index from s+D(c,i) to min(Hᵢ,H(c)−D(i,c)). Allow the next start at the previous return, with zero processing delay. The shortest round lasts L=maxᵢ(D(c,i)+D(i,c)). The latest start is S=min(H(c)−L,minᵢ(Hᵢ−D(c,i))). Earlier starts can only help, so the maximum is max(0,1+floor(S/L)). This counts opportunities in the order. The archive contains no verified series of fresh message and reply choices.

At observer 0 the limiting peer is **1565594275**, B's supplier in slot 1. This is an offset from the common address base. The full address is in the receipt. The earliest tight chain is **0 → 3,729 → 7,458** and the latest is **6,494 → 10,223 → 13,952**, with the middle index on that peer's clock. Waiting one more count to start exceeds the return limit. As a synthetic control on independently truncated records, extend only observer 0 by 964 intervals and each of the three distant histories by 948. Exactly two full rounds fit. Removing one interval from any extended history defeats the second round.

A larger simulation with one common halo would obey an additional constraint. The distances to that halo, and hence the maximal certified depths, differ by at most Dᵢⱼ. To reach 14,916 at observer 0 with unchanged thresholds, the seven depths must rise by at least **964, 964, 964, 964, 950, 952, 948** in panel order. This follows by subtracting each distance from 14,916. The synthetic control isolates the timing constraint. It is no forecast of new sphere data.

Of 63 nonempty peer subsets at 0, 56 include a distant peer and permit one round. The remaining seven permit 6,976. Across all 441 choices of starting observer and nonempty peer set, the unique largest group permitting two rounds consists of observer 0 and offsets 1597151106, 1597151119 and 1597151113. Even the shortest cross-group threshold is 3,726. Two rounds would require at least 14,904 intervals.

The [Level 4 score and clock test](../row_27/score_clock_link.md) at K=2²⁰−2 needs 2K+4=2,097,152 counts just to reach its second appointment. Even a supplied one-to-one mapping to these journal intervals with zero apparatus delay would exceed every prefix. The primary and the continuing release are distinct experiments.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.slice202
.venv/bin/python -B -m "$m.window"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.window_test"
~~~
