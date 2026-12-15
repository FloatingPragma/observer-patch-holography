# Can all three charges separate at unchanged price?

**On the two touching C,L,C launches the chance of both spacings reaching 57 links with exactly the launch electric price is below .99332 at any one later sweep.** This excludes certain separation at that price even with arbitrary rearrangement and interference. A three-rung tolerance already lets a separated preparation match both the launch mean price and the signed fringe used here.

[Bounds and controls](fringe_gap.json) · [Calculation](fringe_gap.py) · [Independent checks](test_fringe_gap.py) · [Equal-price launches](triple_packet.md)

## 2a · Two comparisons on fresh copies

Use [the three live stocks from N or P](work_order.md#2a--three-live-stocks-from-each-inventory), Level 202, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Holders 1557807086 through 1557804864 enrol mobile places 4…449 with entry −3 in thirds and the same parking. Start C,L,C at 220,221,222 or 221,222,223 respectively, with charges +1,−3,+1. Their initial sums of squared electric cuts are r₀ = 5605 or 5598. One rung costs 1/108 radians per continuing write. Apply the registered sweep F from A through G on the 445 links, counting all seven writes including waits. These are simulated follow-ups with supplied preparation, alignment and horizons.

* At any chosen whole sweep count the three occupied places in order and sum the squared cuts r. Accept both spacings at least 57 and |r−r₀| ≤ w. Count all trials. No intermediate reading, no first-passage inference.
* On calibration copies use the [coherent bypass](free_return.md) to read a binary sign of mean s = Re⟨z exp(7i r₀/108) F⟩, z = (−4+3i)/5. Remove the same parked exterior phase throughout. Reference and phase control are supplied. This quadrature commutes with F, as in the [sweep energy comparison](../row_26/mark_limit.md). Keep the **launch** phase fixed. There is no logarithm branch or assertion that the quadrature pays the switch bill.

| w | Maximum signed score allowed on fully accepted inputs, upper bound | Later success probability below |
|---:|---:|---:|
| 0 | .04001 | .99332 |
| 1 | .15601 | .99944 |
| 2 | .19001 | .999955 |

The touching score exceeds .20350. For later success probability p>0, purify and project onto successes, then normalize. The trace distance is √(1−p). The signed observable has norm at most one, so s ≤ upper + 2√(1−p). This proves the table, including mixtures. Use a lower confidence endpoint for s when measured. A hit-rate error e costs 2e in score, plus any phase error in radians. With an unknown common phase, two quadratures still give a launch modulus above .25158 versus upper bounds .209 and .200 respectively at w=0.

G only serves 45–46. Requiring those places vacant makes the terminal price the full active G price. At w=0 the same bound even covers a sharp G measurement followed by the spacing test. A lone occupant gives a two-word price in rungs diag(a,b)+27π(I−X), X the exchange, with distinct integer electric sums a,b. The cut changes by an odd number. An integer eigenvalue j would require (a−j)(b−j)+27π(a+b−2j)=0, impossible by irrationality. Two occupants fail the spacing test. This exact spectral statement supplies no finite precision for the sharp instrument. G itself need not be conserved.

## 1 · Bound on the whole accepted space

For the launch to return in one sweep, every cut must pass zero net charge. Each link acts only once. Thus none of the four unequal bonds can exchange. Their electric changes on exchanging are −5,32,−24,9. Multiply the four stay amplitudes from exp(−i[diag(0,d/108)+(π/4)(I−X)]) with these changes d, after removing the common electric phase. This gives s = .2035092742 to ten decimals, independent of the positive colours.

For ordered sites x,y,z the electric sum is 5601 plus the dot product of (x−221,y−221,z−221) with the slopes of that ordering. At both spacings ≥57 the excess for C,C,L with slopes (5,3,−15) is at most 1519−27·57 = −20. For L,C,C with (−27,11,9) it is at least −1596+43·57 = 855. Only C,L,C with (5,−21,9) qualifies. The calculation solves the integer equation for y at each allowed price, retaining both ends and every translation.

Starting there, each charge moves at most seven places in one sweep. Their ranges are disjoint. Hence the compressed compensated sweep M has entries given by products of three one-charge amplitudes with those slopes, times exp(7i(r₀−5601)/108). Each includes the electric price at every wait. Only endpoints are restricted. Colours retain their order, so the matrix acts identically on every colour component. The test covers superpositions across all allowed places and prices, including correlations with inert records.

At w=0 the modulus bound is the largest half-sum of absolute row and corresponding column sums, by 2|a b| ≤ |a|²+|b|². For the signed test certify cI−Herm(zM) against a positive Gram matrix LDL†, with c = .040, .156, .190. The sparse solver only proposes factors. The code checks D diagonal in (0,1), sum of |L|² below 14000 and Frobenius residual below 10⁻¹⁰.

**Numerical allowance.** Use ordinary binary64 rounding with unit bound 2⁻⁵². Complex interval arithmetic checks all initial exponential and gate entries to 10⁻¹⁵. Each of seven unitary layers has at most two entries per row and column. Two complex products, addition and a phase product cost below 10⁻¹³ in column 2-norm per layer including gate errors. Three propagated factors and the final phase easily fit 10⁻¹¹ per assembled entry. With dimension below 10000 this costs at most 10⁻⁷ in operator norm or absolute row sum. For the Gram reconstruction the Frobenius error is bounded by γ(32·10002) times 15000, below 1.1·10⁻⁶, where γ(k)=k·2⁻⁵²/(1−k·2⁻⁵²). This allows 32 roundings per complex term and uses ‖|L|D|L|ᵀ‖_F ≤ ‖L‖_F². Subtraction costs below 10⁻¹⁰ and even 10⁸ squared entries at 16 roundings each cost below 10⁻⁶ relative in checking norms. Underflow contributions are negligible at this scale. Reserve 10⁻⁵ overall.

## Why the price window matters

Take X = (4,267,449) or (221,319,449) respectively and Y one step right on the first site. Their rungs relative to launch are −3,+2. The normalized amplitudes √.4 and ±(3−4i)√.6/5 give the launch mean G price. The two signs give scores .26164 and −.08106, or .20495 and −.15944 respectively. Mixing or varying phase matches the single launch score. These are supplied alternatives, without a claim the free evolution reaches them.

The [shifted launch and its separated twin](triple_packet.md) even agree on the initial G and A spectral distributions. This fringe separates them. It constrains a terminal charge and price comparison on one subinventory. The full N and P groups, a single escaping member, transient spending, asymptotic binding and a rest mass remain outside the result.
