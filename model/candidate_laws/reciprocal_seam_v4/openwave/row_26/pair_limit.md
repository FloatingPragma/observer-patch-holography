# Can two homes always recover the exchange sum?

**No. For one recorded group, every choice of two homes misses an action difference above .06719 radian, even at perfect resolution.** The indistinguishable preparations can depend on the two homes. Compare the [three-home detector](face_meter.md) and [individual contact readings](exchange_meter.md).

[Contrasts](pair_limit.json) · [Interval check](pair_limit.py) · [Independent replay](test_pair_limit.py)

## 2a · The same two homes on every trial

Use catalogue group 4076866754, Level 202, radius 13,952, seed 2026120202, shot 0, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The [order table](tree_orders.py) gives pattern CBADAD. Homes 0 to 5 are offsets 1358967363, 1358967360, 1358966912, 1358955584, 1358967680, 1358967683. Re-enrol with the same held exterior and [field convention](member_correlation.md#the-reading) at f=−1. Visit 23 and 45 together, then 14, then 01 and 24 together. Repeat once, counting waits. Read the two selected lower-presence bits after six matched counts. Retain the entire joint histogram.

The simulated follow-up supplies coherent alternatives with exactly one neutral upper replaced by a vacancy at home 1, 3 or 5. Use that order. Normalize the following five columns individually.

    (1,−1,0), (0,1,−1), (1,0,−1), (1,−1+i,−i), (1,1,1).

For each launch the target is the sum over the first five contacts of the expected exchange term immediately before its visit, relative to the intact baseline. No intermediate detector marks a transfer. Subtraction of a common baseline cancels between mixtures.

## A finite obstruction

For a fixed pair of homes form a 3 × 4 matrix from the first three outcome probabilities on the first four launches, subtracting launch five from each column. Use the four alternating signed 3 × 3 minors as coefficients c₁…c₄. Append c₅ equal to minus their sum. Expansion of a determinant with a repeated row gives zero contrast in each outcome, including the fourth by normalization.

Let m be half the sum of the absolute coefficients. The positive and negative parts divided by m specify two lotteries over the five launches. Keep the draw private. For each of the 15 pairs the calculation encloses the absolute contrast in exchange sums strictly above .06719 m. This also proves m is positive. For example, on 05 the gap is .067196096922 radians to displayed precision. Any estimator using just that pair's distribution incurs error above .03359 radians on at least one lottery.

The enclosure uses 128-bit complex ball arithmetic. Within a layer the generator splits into disjoint active turns and diagonal prices on idle links. Each turn updates only its own field. For the ordered local electric prices a,b, let g=π/4, d=(b−a)/2 and h²=g²+d². After removing the common phase exp(−i(a+d+g)), the stay and exchange amplitudes are cos h+i d sin(h)/h and i g sin(h)/h. Identical labels pay just the electric price. The exchange contribution on a normalized column v is g‖v−Sv‖²/2 with S the full swap including the write. The test separately propagates the rounded lotteries with the dense registered gates.

The conclusion concerns one fixed pair at this stop, with the stated coherent launch family. Varying the reporters between trials, measuring occupancy, retaining preparation labels or restricting to sharp launches changes the test. The inferred quantity is an exchange action, with no rest-energy or geometric identification.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.pair_limit"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_pair_limit"
~~~
