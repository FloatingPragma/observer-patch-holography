# A stationary timing check over 10,224 intervals

**The seven journals constrain optical timing much more tightly than they constrain proper time.** On one static interpretation, observer 0 assigns B a mean of 1 ± .000098 central ticks per entry. The [shared time coordinate](common_time.md) uses c6 ticks. Taking them as equal local proper durations fixes q = 1 by declaration and leaves a finite interval for the lapse.

[A weaker set of assumptions](positive_order.md) uses only the dependencies observers have. It permits arbitrary nonnegative waiting and supplies controls for all seven histories.

[Seven histories](../slice202/ranges.md) · [Thresholds and limits](threshold_clock.json) · [Exact calculation](threshold_clock.py) · [Tests](test_threshold_clock.py) · [A static horizon comparison](../row_28/optical_patch.md)

See the [flat and curved controls](resolution.md) for a direct test of which timing shifts would change this order.

## Which records enter?

Use the seven covered histories from Level 202 radius 13,952, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. C is observer 0 at offset 1597151118. B and its nearer neighbour H are 1565594273 and 1565594284. Count from each receiver's own home. All seven offsets and the 42 comparisons are in the receipt.

The [previous-version recursion](../slice202/ranges.md#the-full-dependency-order-on-seven-histories) gives i(n) preceding j(m) precisely for m−n ≥ Dᵢⱼ on distinct histories. This concerns dependencies, including consultation. A home report is sent once. B(j) need not contain any newly emitted pulse that reaches C. The [proof of the order](../../../../../Lean/Geometry/ObserverReceiptShells.lean) and the extra optical interpretation below are separate.

Withhold both C–H thresholds. B reaches C at 3728 and reaches H at 1, so H needs at least 3727. Through **each** of C's three suppliers H can reach C in 3726 + 1. All required events exist. The same holds in reverse. Both held thresholds are 3727. This checks the agreed dependency table by composing paths, without treating the routes as independent timing samples.

## The long interval

Test whether precedence is exactly causal accessibility between fixed stations in a time-independent reciprocal optical metric. Require the triangle inequality. Use C's equal proper increments as unit and set T_C(n) = n. For any increasing B clock write T_B(j) = j + σⱼ. Let d be its optical travel time to C. C(j+3728) includes B(j) in its past and C(j+3727) does not. Thus

    3727 < d + σⱼ ≤ 3728        for j = 0,…,N = 10224.

The upper count is 13952−3728. Subtraction at the two endpoints bounds the mean deviation from one by less than 1/N. This uses the one-way threshold and extends the [reciprocal baseline](../row_28/optical_patch.md#the-long-timing-baseline). It gives no pointwise rate bound. If each comparison inequality admits ε central ticks of slack, replace 1/N by (1+2ε)/N.

## Sharp limits with constant rates

Allow arbitrary epochs. Suppose all rates are constant in the shared optical time. Write b and h for B's and H's deviations from one. Define oᵢ = Tᵢ(0) + dᵢC − DᵢC. At B the strip above becomes −1 < o_B + jb ≤ 0. The missing threshold alone is available also at j=N+1. The pair therefore requires −1/(N+1) < b < 1/N. The corresponding H strip extends through N+1, so h < 1/(N+1).

Project through H. The optical triangle and B(j) preceding H(j+1) require

    o_B + jb ≤ o_H + (j+1)h,       0 ≤ j ≤ M−1,    M = 10237.

At the last start use o_B > −1 and o_H + (N+1)h ≤ 0. At the first use o_B ≤ h. Finally H(0) misses B(0) and H(M) precedes B(M+1). Subtraction gives Mh < 1 + (M+1)b. Together,

    −(M+1)/[(N+1)M+M+1] < b < [1+(M−N−1)/(N+1)]/(M−1).

These denominators in reciprocal form are about 10225.00127 and 10224.00117. The small gain over the pair needs exact timing. With ε slack per original inequality and exact triangle, a conservative upper numerator becomes 1+3ε+(M−N−1)(1+2ε)/(N+1), and the magnitude of the lower numerator becomes (1+3ε)M+1+2ε. The extra allowances come from the two C comparisons, the relay and the separate H rate bound.

The [rational witnesses](threshold_clock.py) attain both endpoints when misses may include equality. For every ordered pair, test the first and last available starts at offsets D and D−1. Affinity covers the intermediate starts and monotonicity covers all other differences. Check every optical triangle. Mixing each limiting solution with any positive fraction of the common unit-rate solution with distances D makes every miss strict. This proves sharpness for an arbitrary static optical metric on these seven stations alone. It does not require a smooth embedding or include additional home events. If missing dependencies may be causal, even b = 1/6400 works for all positive comparisons in the [control](test_threshold_clock.py).

## What remains unmeasured

If B has constant lapse L relative to C, then its mean proper time per entry in central units is L times the mean optical increment. For affine clocks the bounded ratio is q/L = 1+b. If the proper-time identification is relaxed, a positive static conformal change equal to one at C and arbitrary at B preserves all light cones and changes q. With q = 1 imposed, the [finite resolution control](resolution.md) still admits different lapse ratios. Additional arrival bins cannot break this ambiguity by themselves. A separately calibrated oscillator on those same histories or an independently established geometric lapse law would change the inference. The journal player displays receipt shells. The display radius does not measure that lapse, gravitational time dilation or bending.

~~~sh
p=model/candidate_laws/reciprocal_seam_v4/openwave/row_27
.venv/bin/python -B "$p/threshold_clock.py"
.venv/bin/python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$p/test_threshold_clock.py"
~~~
