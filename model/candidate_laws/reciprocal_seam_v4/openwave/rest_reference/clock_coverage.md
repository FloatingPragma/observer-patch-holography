# Which guide can all seven receivers check?

**Only one of nine.** Observer 0 and its three suppliers received the
initial loads at all 72 holders of the [mass table](mass_table.md).
B and B's two comparison partners received eight each, all on group 5
entry 21352. Even on this common guide, seeing an initial report and
receiving an answer to a fresh question have very different deadlines.

[Journal extract and bounds](clock_coverage.json) ·
[Calculation](clock_coverage.py) · [Checks](test_clock_coverage.py)

## 2a · What arrived

Use the Level 202 radius 13,952 shared primary, campaign
`20261213-v4-r13952-01`, release `20261203-electric-seams-v1`,
seed 2026120202, [manifest](../slice202/receipts/level202-r13952/manifest.json)
SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
The extract checks all seven mounted journal hashes against the
[verified index](../slice202/ranges.json). Each entry gives the receiving
holder's count since its own home, ingress slot and initial load.
A missing entry means outside that certified prefix. Use the last eight
holders in each [path](spatial_inputs.json), keeping the group with its
entry number.

On 21352 the agreed loads in seat order are **2,2,0,0,1,1,2,0**. At
seat i=0…7 observer 0 (offset 1597151118) receives that report at
2576−i via slot 2. B (1565594273) receives it at 4996−i via slot 0.
Their reception commits are incomparable by the [dependency rule](../slice202/ranges.md#the-full-dependency-order-on-seven-histories).
The difference 2,420 is below their threshold 3,728. In contrast the
end seats differ by seven counts at both receivers, forcing exactly
seven enrolled steps between them by the triangle inequality and the
seven path edges. This fixes a dependency distance without a ruler in metres.

None of the nine initial load lists matches the one lower and seven
vacancies in the return experiment. The field profiles and fresh launches
are supplied separately. Two follow-ups differing only in these settings
have **identical** archived reports. Reading a pattern in the arrival
counts cannot decide which follow-up occurred.

## 2b · A timing test of a proposed transfer

Give a hypothetical message every dependency opportunity, zero processing
and reset delay, aligned count indices and one productive interval per
continuing write. Assume fresh copies used serially on one guide and a
common start after all eight holders can receive the chosen instruction.
These are generous timing assumptions. The [archive](../slice202/window.md)
delivers initial reports only.

Let observer 0 choose after receiving all eight reports, the last at t.
A fresh question can reach every seat by index 2t. An answer from every
seat back to 0 has at most 13,952−3t intervening counts. Only 21352 has
nonnegative budget, **6,224**. On the other eight guides even the nearest
seat cannot answer in time. In particular the [opposed branches](branch_ratio.md)
on entry 1235 use a separate continuation.

For an answer from seat 7 alone (1596140509), subtract its own receipt
distance from each receiver's horizon. The last possible answer index is
11,383 for 0 and 5,249 for the whole panel. At three writes per trial the
start at 5,152 leaves **2,077** trials for 0 but only **32** for the panel.
A prearranged start at zero would allow **1,749** for the panel.
These are capacities in the specified order, with one aggregate answer
at the end. They give no actual messages, fresh preparations or experiment
at these dates.

## 2a · Could the decision be made in that time?

Hide one fair choice of the balanced or insert setting at f=−1 for all
trials. Use only terminal bits, no controller labels. Their predicted
line separations on the specified repeat are zero and .016647725 radians
per sweep. The following uses independent fresh releases and allows
10⁻⁸ absolute error in each simulated probability.

* **End seat.** [Launch and read 7 after three writes](wait_meter.md).
  Return rates are .14028633 and .10885370. Call at least 199 returns
  out of 1,600 balanced. Exact binomial tails using .14028 and .10886
  put either error below 3%. The 4,800 writes fit the centre-only and
  prearranged panel tests. With only 32 trials even the optimal decision
  succeeds with probability below .644.
* **Middle seat.** [Launch and read 4](sharp_return.md) (1596140505).
  Even choosing stops 1…6 adaptively on fresh copies with the full 13,952
  counts and no travel cost gives success below **.50136**. At stop six
  the two rates differ by only .00002696. This controls the transfer of
  an ideal rate prediction to a finite sequence of one-bit comparisons.

For Bernoulli rates in [l,u] the sum of squared differences of square
roots of probabilities is at most (u−l)²(1/l+1/(1−u))/4. Divide by the
cost of the stop and maximize to get c per write. The transcript's
squared distance is at most c times its budget. Indeed at each branch
it equals the next-bit squared distance plus the downstream distances
weighted by square roots of the two branch probabilities multiplied
together. These weights sum to at most one. This proves the bound by
induction even with stopping and randomized choices. Cauchy–Schwarz
bounds total variation by the square root of this distance, so fair-prior
success is at most (1+√(c·budget))/2. Here c≤528·10⁻¹² on seat 4. On
seat 7 the bound per three writes is .002556435002.

This test concerns two settings on the same inventory. A common energy
per lower cancels. Neither the dependence distances nor these finite
probability forecasts supply the rest energy, the clock rate in seconds,
or empirical agreement with human mass measurements.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$m.clock_coverage"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_clock_coverage"
# To reacquire the eight-seat extract, append --archive /path/to/observations to the first command.
~~~
