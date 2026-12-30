# Two receipt clocks with different senders

[Two separate groups](arms/README.md) find unequal return counts between successive R ticks on this same blank. The constant-period comparison below uses order alone.

**On a single blank Level 202 train, four comparisons bound the ratio of two uniform periods between 251/252 and 155/154.** Two different senders supply the ticks. The same open interval works across 120 trains if each preparation can set its own offset. A third clock fails a stronger test. On 30 trains no constant periods and offsets can work for that clock and the new one together.

This is level-indexed repair v0.1. The final law remains open. The [selection](SEPARATE.md) used the earlier data. The [transfer plan](TRANSFER.md) fixed the test before the last 54 trains. [Books and full comparisons](pair.json.gz) · [Reader](separate.py) · [Native replay](continue_pair.py)

## 2a · What the two observers count

R (62742) ticks when it receives a payment from F (62737). W (63119) ticks when it receives one from P (63112). B (62832) also counts F. On the four full radius 52 launches, only W counting P passed the [selection test](SEPARATE.md) with R and B. Use W date n, R date n+1/4 and B date n+3/4 at receipt n. These are trial dates. Match the ordinal of each payment at both ends and require earlier events to have strictly earlier dates.

* W and R pass on the 66 earlier histories and all 54 fresh ones. On every panel the allowed W offset at equal rates with R fixed at n+1/4 is exactly (−3/4, 1/4).
* Adding B fails on 18 earlier histories and 27 fresh ones. Adding F's [local gap dates](README.md) to the triple conflicts with W on every history, including the selection trials.
* The 19 observers compare all their entries through settlement. Expanding ten panels to every working observer gives the same pass or failure on each. Repeated deterministic preparations share records. The counts measure coverage.

Within each window, compare full, first-two and blank launches at all tested spacings. P's entry 35 is the first that differs. W's book stays identical for 265 entries at radii 48, 50 and 52, 271 at 56 and 58, 277 at 60 and 283 at 64. That is 45, 46, 47 and 48 unchanged ticks, respectively. W is insensitive to these changes throughout the early flight. The two senders still interact through the network.

## 2b · A bound without carrying a clock setting across runs

Write R dates as i and W dates as b + jt. The blank train at radius 64, window 71, gap 6 alone gives the following paths. A subscript counts receipts.

* W₅₉ precedes R₅₉. R₃₁₀ precedes W₃₁₁. So 252 W periods span more than 251 R periods.
* R₁ precedes W₃. W₃₁₁ precedes R₃₁₁. So 308 W periods span less than 310 R periods.

The reader checks those paths on a second graph built by matching entire contact lists. For each train and each endpoint of the interval, it checks that some offset satisfies all the weak inequalities. Taking a weighted average with the strict solution at t = 1 gives strict solutions throughout the open interval. Any such assignment extends to unmarked events by placing them in order between the marks.

If the offset must also stay the same between preparations, the exact open interval tightens to **254/255 < t < 166/165**. Across the collection W₅₆ precedes R₅₆ and R₃₁₀ precedes W₃₁₁. Likewise R₁₄₅ precedes W₁₄₆ and W₃₁₁ precedes R₃₁₁. The reader eliminates the common offset from every inequality to check sufficiency.

### All working observers

The periods below are in R units, with the offset free on each run. The last column also fixes B at n+3/4 and R at n+1/4. At unit period the allowed W offset in that column is (−1/4, 1/4) wherever a solution exists. At another period t take the greatest earlier anchor date minus jt and the least later anchor date minus jt over all W marks j. Those are the open offset bounds.

| Radius, window, gap | Books | W period against R | W period with both anchors |
| --- | ---: | --- | --- |
| 52, 55, 2 | 9,212 | 213/214 to 136/135 | 427/428 to 533/532 |
| 52, 59, 2 | 10,588 | 223/224 to 141/140 | 447/448 to 553/552 |
| 60, 63, 6 | 12,056 | 238/239 to 297/295 | None |
| 60, 67, 6 | 13,626 | 244/245 to 303/301 | None |
| 50, 53, 6 | 8,564 | 206/207 to 132/131 | 413/414 to 517/516 |
| 50, 57, 6 | 9,890 | 219/220 to 138/137 | 439/440 to 541/540 |
| 58, 61, 6 | 11,308 | 232/233 to 291/289 | 465/466 to 571/570 |
| 58, 65, 6 | 12,828 | 240/241 to 299/297 | None |
| 64, 67, 6 | 13,626 | 245/246 to 305/303 | None |
| 64, 71, 6 | 15,286 | 250/251 to 155/154 | None |

### Why B fails

On the full gap-2 train at radius 60 in window 63, B₆ precedes W₇, W₁₇₆ precedes B₁₇₅ and B₁₉₁ precedes W₁₉₂. The difference between the dates of Bᵢ and Wᵢ₊₁ changes sign twice. No affine function does that. This excludes every pair of uniform rates for W and B even without R. The same test succeeds on all 30 affected nonblank trains. The 15 affected blanks lose the first comparison. They admit a W period slightly longer than R's with the original B and R dates.

### What the clocks say about a flight

On both original short full trains, take [F entry 47 through B entry 54](../../../../../../../particle_identification/photon/three_flights/pilot/radar/source/retained/common_clock/witness/leg_time/first_receipt/README.md). The launch falls strictly between W ticks 7 and 9 and the arrival between 8 and 11. In R's book the launch lies between 7 and 8 and the arrival between 9 and 10. Thus the flight takes **more than one and less than three R periods**, and less than four W periods, if the respective clock is uniform. The earlier upper bound of two B periods still uses B. These are different units. No measured conversion to proper time or to a separate guide follows. The order also allows uneven clocks.

Run `python -IBS separate.py` here. With the native dependencies run `python -IB continue_pair.py`. The latter reproduces the four earlier complete panels with the fourth counter and collects the 54 new histories. The SHA-256 of `pair.json.gz` is `332f006cc36ebb2cbd780198608ac021100b22ef5b358d51514b7c60e89b9d8c`.
