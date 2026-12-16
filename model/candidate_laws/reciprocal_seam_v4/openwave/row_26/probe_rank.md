# What can a single receiver infer from home returns?

**One charge and one yes or no question suffice to recover the conserved exchange on any steady launch.** Ask on independent copies at visits 2 through 20. If the exterior agrees on both cuts, visits 2 through 5 already determine every steady change. This is possible at each of the twelve receivers.

[Interval calculation](probe_rank.py) · [Linear readers](probe_rank.json) · [Independent replay](test_probe_rank.py) · [Two remaining directions](dark_pair.md) · [Moving preparations](../row_23/steady_filter.md)

## 2a · Use a different stopping time on each copy

Follow the [zero-field visitor protocol](visitor_echo.md) at Level 202 r13952, entries 1235, 1544 and 21352, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Use just the +1 charge in thirds. Count all continuing writes from the matched release. Visit n is three writes after visit n−1. Only the spoke changes the home answer, so the end of its three-write period gives the same probability. Keep the visitor coupled continuously until the requested stop, without observing any earlier result.

For Q use `short` or `longer` from the [receipt](probe_rank.json), at the actual receiver. Multiply the first coefficient by 1 and the rest by the observed probabilities starting at visit 2. Sum. For the `matched` reader use only the four differences starting at visit 2. These are predictions of the exchange on the unprobed guide. The [local blank condition](../row_23/neutral_response.md) and the [relation to active prices](../row_23/neutral_balance.md) specify the interpretation.

| Preparation and target | Visits | Worst absolute gain across 12 receivers |
|---|---|---:|
| Matched change in Q | 2…5 | 134 |
| Steady Q | 2…20 | 21,374 |
| Steady Q with more stops | 2…32 | 286 |
| Home probability at 33 | 2…32 | 10 |

Multiply the gain by a uniform error on the respective probabilities or differences and add 10⁻⁸ for coefficient rounding with the calibrated apparatus. Include the error of the held reading separately. The table gives required resolution. These are computed probabilities on supplied copies. A [finite choice of waiting times](../row_23/steady_filter.md) also works for moving launches.

## 1 · What the finite calculation proves

Stationary means invariant after the B then A sequence **before** attaching the visitor. There are 22 real directions including normalization. Let Z be the sum of the odd projectors over all fifteen pairs of neutral slots. It commutes with every permutation. For any specified home charge outcome, each path just reorders the six remaining letters with a scalar amplitude independent of whether each neutral is 0 or 4. Identify the output slots in a fixed order. Each path map then commutes with Z, and so does the probability effect including all interference terms. The same holds for Q.

Discarding coherences between different Z eigenspaces preserves stationarity, every such observation and Q. The integer kernel in the calculation gives dimension 20 after this restriction. All four [exterior-matched](crossing_bit.md) differences already respect it. The [complement test](dark_pair.md) independently exhibits the other two directions. A normalized steady launch therefore has 19 free observable coordinates in this comparison.

The calculation propagates the 20 allowed starts through all 140 visitor placements and words, enclosing each two-by-two factor at 320-bit precision with Arb. Project the resulting effects onto the integer basis by the real Hilbert–Schmidt pairing. For every guide and site the following square determinants exclude zero.

* Four matched effects at visits 2…5 on the four matched differences.
* The trace and nineteen effects at visits 2…20 on the twenty directions.

Any small Hermitian traceless displacement from the uniform reference is allowed on the corresponding subspace. The bounds are therefore sharp for identifying **all** these coordinates with binary rates. Visit 1 has no source sensitivity. The last coefficient for Q in the square steady system also excludes zero. The earlier visits alone cannot determine Q on that family. This lower bound concerns the specified sequence. The longer reader uses the left inverse from the Gram matrix. The tests replay an independent native generator and check a held visit. A single moving launch without averaging can give a different Q.

## 2b · What remains to calibrate

The receivers agree on the source and can [predict a two-charge collision](pair_probe.md). A [separate neutral history](shared_source.md) can complete the preparation information. Neither fixes a physical area from those frequencies or relates the record count to a proper time. Those identifications must survive a change in the source.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.probe_rank` from RER.
