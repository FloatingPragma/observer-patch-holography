# One stock away from a touching pair

**At any chosen whole sweep, the probability of one stock separating by at least 100 links from a still adjacent pair and the price changing by at most three rungs is below .947.** This includes either positive leaving, either side, either charge order in the pair, and both ends of the guide. The test covers both touching C,L,C launches. Requiring 95% separation with this shape forces a mean absolute terminal price change over .18 rungs, counting even the misses in the denominator.

[Receipt](single_return.json) · [Calculation](single_return.py) · [Independent checks](test_single_return.py) · [Earlier test for L alone](lower_escape.md)

## 2a · What the holders record

Use the [three live stocks from N or P](work_order.md#2a--three-live-stocks-from-each-inventory) on Level 202, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Holders 1557807086 through 1557804864 enrol places 4…449. Keep the parking, incoming field −3 in thirds, and charges +1,−3,+1. Release on 220,221,222 or 221,222,223 before A. Count every continuing write including waits. Stop after any predetermined number of A…G sweeps, with no intermediate measurement. The preparation, alignment and observation horizon are supplied in these simulated follow-ups.

Read ordered occupied places and charges. Call the event with spacings (1,≥100) or (≥100,1) S. Compare two price instruments on separate launches.

* Sum the squared electric cuts from the same layout.
* First measure the full G price sharply, then record the layout. Keep the effect of that measurement. G serves only 45–46. The initial G price is sharp and equals the electric price.

Write Δ for the signed difference from 5605 or 5598 respectively, in rungs of 1/108 radians per continuing write. On either protocol the bounds are

    Pr(S and |Δ|≤3) < .947,        E[1_S max(0,1−|Δ|/3)] < .890.

Thus E[1_S |Δ|] > 3(Pr(S)−.890). The .18 floor at .95 is an **absolute endpoint** comparison. Either sign is allowed. It gives neither a net work requirement nor the largest amount borrowed during the flight. Include errors in Pr(S) before applying it. For the weighted reading, an absolute price error e costs at most e/3 plus any error in the event itself. The sharp window also requires resolving its boundary, including outcomes exactly at three.

**Control.** Prepare C,L,C on 28,141,142 or 29,142,143. Both protocols give S with Δ=0 at release. Charge, exterior, initial price and calendar alone allow this. The additional constraint comes from the returns of the touching launches.

## 1 · Allow the exchange to change the price answer

Enumerate the layouts of S using [the three price slopes](fringe_gap.md). If G is occupied, any connected two-word block has electric diagonal differing by at most 40 rungs and exchange norm 54π. Hence a layout more than 215 rungs from the launch cannot contribute to a sharp hit, even after measurement. The [independent check](test_single_return.py) enumerates every side and order by summing the four constant-field segments. Inside 215 any hit candidate touching G has only a positive at 45 or 46 and the pair to its right.

For electric offset d at 45 the G offsets are

    d + 5/2 + 27π ± √((27π)²+25/4).

The only G hits in those blocks are on the second launch, at d=−4 or −172. The latter gives +.18283672 even though the two electric answers are −172 and −167. Retain both positions of each such block. Both pass S. The other near-price layouts come from the electric test, including one with L to the right of the adjacent positives per launch.

Let V contain all retained position columns, 56 or 62 in either symmetry of the positives. The near-price effect for either instrument is bounded above by VV†. For the weighted effect use V diag(w) V† with w=1−|Δ_electric|/3 on electric hits except in the retained G blocks. There use .95 on both positions, since every hit there costs at least .15 in magnitude. This diagonal upper bound works even for a coherent input to the last price measurement.

## Many free returns, no observing in flight

Use the [return Gram proof](lower_escape.md#1--free-return-amplitudes-bound-a-later-hit) with 245 lags. In that proof replace V by V diag(√w). For evolved launch x the two norms to bound are ‖V†x‖ and ‖diag(√w)V†x‖. In the second case let z be the unit direction of diag(√w)V†x when nonzero. Compare x to y=V diag(√w)z. Then ‖y‖≤1 and their overlap is the required norm. This proves the same trace inequality with the terminal matrix B multiplied on both sides by diag(√w). Search over auxiliary mixtures only proposes weights in the inequality. For each proposal the calculation bounds B on the **whole** terminal space. Both colour symmetries pass separately, so mixtures, coherence across signs and inert spectators are allowed.

Compute launch returns as in the earlier proof. For terminal returns use three mutually orthogonal restricted spaces in the calculation only.

| Separation | First part | Second part |
|---|---|---|
| C left | C on 4…87 | LC or CL on 88…205 |
| C right | LC or CL on 292…396 | C on 397…449 |
| L right | CC on 4…64 | L on 65…160 |

Each restriction keeps both ranks of the pair interacting and replaces the missing crossings with electric waits. The product of the two restricted returns gives its block. Within each product the norm on an attempted exit is bounded by the square root of the sum of the two squared boundary norms, using Frobenius norms on the separate sets of input columns. This bounds arbitrary entangled combinations since the other factor has operator norm one. Take the maximum over the three orthogonal spaces. Use their direct sum, extended by identity elsewhere, in the [first and last changed visit estimate](revival_gap.md#certifying-the-two-bounds). It allows all interactions between exits, including returns to a different block.

**Numerical margins.** Keep the [binary64 bounds](lower_escape.md#checks-and-resolution). For the terminal propagation use 4·10⁻⁷ per boundary norm, covering 1715 writes at 10⁻¹¹ each for up to 115 input columns per factor, combined in quadrature. Keep 10⁻⁶ per final return and the diagonal-sum error propagation. Each 246-term trace reduction now produces at most 62 rows and columns. With γ=32·246·2⁻⁵²/(1−32·246·2⁻⁵²), even 10γ·101·246 per entry times 62 is below .000028. For the Hermitian upper bound check a Cholesky factor of the proposed ceiling minus B with 10⁻⁶ added to the ceiling. The factor norm is below 100 and residual below 10⁻⁹, so roundoff in this check costs less than 10⁻⁷. The 10⁻⁴ allowances on both traces and 10⁻⁶ on the overlap cover these margins. The receipt records common verified ceilings, independent of optimizer details.

This test leaves a remaining pair wider than one link, first passage, unconditioned escape at unrestricted cost and identification of a bound nine-member composite open. It supplies no absolute mass or N/P ordering. Settings were selected after exploration. Run `python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_13.single_return` in the repository environment to print the receipt.
