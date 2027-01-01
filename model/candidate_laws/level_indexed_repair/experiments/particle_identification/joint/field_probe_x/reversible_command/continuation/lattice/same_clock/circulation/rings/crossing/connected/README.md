# Does the common settlement trend explain the sign?

**2a and 2b · Thirty complete Level 1 releases.** A common rise and fall during settlement can affect a correlation. Removing the mean over openings reverses one of the eight full-length signs in the [planned comparison](PLAN.md). A wider reflection test still fails in every panel and direction. The failure persists in the middle stretch.

## Align the observers’ readings

Use the [directed crossings](../README.md). For instance, observer 7 compares its record through the tenth receipt from 0 with its record through the tenth receipt from 0 on each other opening in the same panel. It reads the squared circulation $Q$ on the same two loops. The matching concerns **which payment arrived**. Its dates among all receipts can differ.

For each directed contact, keep the leading marks through the last ordinal reached on all $n$ openings of that panel. Compare nine consecutive marks at every available start. Repeat after dropping the first and last quarter of those marks, rounded down. Pool by direction across 102 contacts. The first two panels use archived books. The last two use increasing priority and seeds 2027010100–07 and 2027010108–15.

At one start let $L_a$ be twice the fourth forward difference minus the second, counting outwards to the left of the middle mark on opening $a$. Define $R_a$ likewise on the right. Reflection reverses the sign of a difference. The centered sum, multiplied by $n$ to use integers, is

$$
-n\sum_a (L_a-\bar L)(R_a-\bar R)
= -n\sum_a L_aR_a + (\sum_a L_a)(\sum_a R_a)
= -\sum_{a<b}(L_a-L_b)(R_a-R_b).
$$

The [reader](check.py) computes the last expression independently by subtracting the two books’ Q readings at each mark first. This cancels **any** additive trend common to those openings on that contact, even a different offset at every ordinal. No opening has to represent the average.

## One sign changes

The raw and trend columns are the signed sums for the uncentered readings and their common means, with the same factor $n$. Subtract the trend column from the raw column. Windows count starts across openings. Up means the receiving endpoint has the higher register number.

| Panel | Direction | Windows | Raw | Trend | Centered | Middle windows | Middle centered |
|---|---|---:|---:|---:|---:|---:|---:|
| First six | Up | 100,236 | −607,356 | −273,756 | −333,600 | 48,192 | −148,171 |
| First six | Down | 99,972 | −469,596 | −103,265 | −366,331 | 47,784 | −193,862 |
| Other eight | Up | 132,896 | −1,155,568 | −242,745 | −912,823 | 63,744 | −54,661 |
| Other eight | Down | 132,592 | −811,696 | −69,387 | −742,309 | 63,472 | −620,005 |
| New 00–07 | Up | 133,200 | −1,544,992 | −200,898 | −1,344,094 | 63,968 | −386,284 |
| New 00–07 | Down | 132,864 | −1,517,824 | −230,883 | −1,286,941 | 63,504 | −696,798 |
| New 08–15 | Up | 133,088 | −125,376 | −128,955 | 3,579 | 63,904 | 183,154 |
| New 08–15 | Down | 132,760 | −1,081,504 | −220,901 | −860,603 | 63,608 | −558,226 |

**The last Up forecast missed.** On exactly these windows the raw result was negative. The common mean contributes an even more negative amount. The middle control is positive here even before centering (+186,816).

**Additional test after inspecting the forecast.** A reflection-positive time-even interpretation of these centered window distributions requires the same nonnegative sign for every linear combination of the four differences. The fourth difference alone gives a negative sum at full length in all eight comparisons, including −9,336 on the missed forecast. In the middle it gives seven negative sums. In the remaining case, New 08–15 Up, the second difference minus twice the third gives −66,952. The matrix and the original forecast answer different questions.

This checks a particular treatment of fluctuations at shared crossings. Removing an additive mean leaves changing variances, differences in how long runs last and possible dependence on earlier arrivals. It establishes neither stationarity nor a population bound. An energy spectrum does not follow.

Run `python3 -IB check.py` here with NumPy to check both archived panels. Add `--native` with a C compiler for both new panels, including agreement with the scalar implementation.
