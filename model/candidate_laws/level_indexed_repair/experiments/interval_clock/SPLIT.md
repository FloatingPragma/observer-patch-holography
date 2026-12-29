# Can an observer date the whole trip by counting receipts?

On level-indexed repair v0.1, register 2302 on Level 3 compares its
third, twenty-first and thirty-ninth receipts. The two shorter
intervals each contain 440 interior receipts. The whole contains
3,082. If each count measured the same multiple of flat four-volume,
the whole would need **at least 7,040**. The test allows the receiver
to accelerate and its local rate to change arbitrarily. The final
repair law remains open.

## 2b · A test with one receiver and its correspondents

Use the [same settled books](README.md#1--opening-and-replay). Fix an
observer O and take its closes 1 through 13, every third receipt.
Count all registers' receipts causally between each pair of closes.
Use the local book orders and the issue and receipt of each payment.
The main comparison excludes both tips. This analysis follows the
[cover test](README.md#can-these-clocks-measure-four-volume) on the
existing data.

Let V be a volume estimate for a diamond in a single flat 3+1D
description, with V = K times the fourth power of the timelike
separation and a common K > 0. For three events in causal order the
outer separation is at least the sum of the two inner separations.
Indeed, in the rest frame of the outer pair, each leg's separation
is at most that leg's coordinate duration. Add the durations. A null
outer interval cannot have positive volume. Consequently

    V(1,13) ≥ (V(1,7)^(1/4) + V(7,13)^(1/4))^4.

The same inequality is necessary if the fourth root is intended to
give an additive elapsed time on O's own path. Equal inner counts
N imply the lower bound 16 N even if O's motion is unknown. The
conversion factor cancels. No fitted tick length or choice of
synchronization can change the comparison.

| Opening | O | Whole | First half | Second half | Minimum relative error for this split |
|---|---:|---:|---:|---:|---:|
| Level 3 | 2302 | 3,082 | 440 | 440 | 39.10% |
| Reversed intake | 2302 | 3,190 | 494 | 494 | 42.49% |
| Level 2 | 382 | 3,816 | 457 | 457 | 31.42% |
| Level 4 | 632 | 3,131 | 464 | 464 | 40.67% |
| Level 202 bounded | 1338 | 3,144 | 470 | 470 | 41.04% |
| Level 3 stock two | 2302 | 5,837 | 777 | 569 | 29.28% |

A half here means six closes. No equality of the two durations is
assumed. Even giving both tips to the whole, neither to the halves
and lowering both halves to the smaller count leaves every row in
violation. On Level 3 the same split also excludes any positive
receipt weights whose maximum divided by their minimum is less than
7,040 / 3,082, using strict interiors. This follows by assigning the
largest allowed weight to every receipt of the whole and the smallest
to every receipt in the two parts. The separate cover test allows
arbitrary nonnegative weights under an additional rate assumption.

## How large a correction would the counts need?

Measure V in common count units. Allow a distinct error per interval
with (1−e) N ≤ V ≤ (1+e) N. For any partition, divide the fourth
power of the sum of the parts' fourth roots of N by the outer N.
Call the largest such ratio R, including the unsplit case. Then

    (1+e) ≥ R (1−e),    e ≥ (R−1)/(R+1).

This is sharp for the inequalities on the chosen intervals alone.
Assign to each interval the largest sum over its partitions of the
lower allowed fourth roots. Concatenating two partitions proves
superadditivity, and the bound ensures every upper limit holds.
An embedding in a common geometry would have further requirements.

[The reader](split.py) matches the payments directly by ordinal and
mask, traces the two tips in opposite directions and checks all 78
sets against a separate reconstruction of the delivered dates.
It finds the largest sums by splitting at each interior close. It
brackets each fourth root by integer arithmetic to within 10⁻⁸.
Using only intervals of at least six closes gives exactly the
one split in the table. Including all intervals of at least three
closes raises the required error above 59% on every opening. With
one-close intervals admitted it exceeds 90%. Small intervals test a
particularly strong assumption of finite accuracy.

These are required corrections to a **raw receipt volume** on
the measured windows. They are not uncertainties on measured
proper time. A count theorem for a convergent sequence, a different
event reconstruction or a different relation between volume and
duration needs its own finite test. The payment order alone gives
no reading of rest energy.
