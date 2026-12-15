# Two returns bound the chance of breakup

**At any chosen write, the probability is below 48% of seeing both spacings at least 100 links, all three charges on places 54…399 and electric price within three rungs of launch.** Each of two touching launches obeys this bound. Independent separated launches at the same price pass all three conditions with certainty at release. Their near return at 679 writes gives the discriminator.

[Receipt](revival_gap.json) · [Calculation](revival_gap.py) · [Independent checks](test_revival_gap.py) · [One-sweep test with different spacing and walls](fringe_gap.md)

## 2a · The comparison

Use [the same N or P parking and three live stocks](work_order.md#2a--three-live-stocks-from-each-inventory) on Level 202, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Holders 1557807086 through 1557804864 enrol mobile places 4…449. Keep the entering field −3 in thirds, all electric waits and the seven-write calendar A…G. These are simulated follow-ups with supplied launch, alignment and observation horizon.

Start C,L,C before A, in order of charges +1,−3,+1. Allow arbitrary colours on the two positives, including coherent combinations. At one preselected continuing write report the occupied places and electric sum r in rungs of 1/108 radians per write. Count every attempt. Only the **terminal** layout must avoid the outer 50 places at each end. There is no observation, restriction or intervention during flight.

| Touching launch | Initial r₀ | [Matched separated control](triple_packet.md) | Accepted layouts |
|---|---:|---|---:|
| 220,221,222 | 5605 | 112,266,387 | 2062 |
| 221,222,223 | 5598 | 110,265,385 | 2038 |

Just after G, the accepted sites also guarantee an empty 45–46, G's sole active link. Here the bound applies to the joint event with **full active endpoint price** within 3/108 of launch. The initial G price is sharp. This does not bound peak borrowing, preparation cost or cumulative expenses. At other writes the comparison uses only the electric sum.

On separate copies compare a compensated bypass against 97 and 194 sweeps. Let F advance seven writes at the current calendar offset, dropping parked phases. Define

    U = i^(−97) exp(679i r₀/108) F^97,   a = Re⟨U⟩,   b = Re⟨U²⟩.

Use binary signs of these means with supplied coherent reference and clock control. The calibration always uses the **initial** r₀. If V is the evolution to the chosen stop, its next sweep is V F₀ V† for the launch sweep F₀. Both means therefore persist. No choice of a logarithm or stationary launch is needed.

## 1 · From two signs to a probability

The finite checks below give two bounds.

* On the touching launches, a>0 and .34+.48a+.18b<.376. For example the first launch has a=.02322±.00020 on the symmetric colour sector and .07103±.00014 on the antisymmetric one.
* On **every** normalized vector y supported on the accepted layouts, Re⟨y,Uy⟩>.984, including arbitrary interference among layouts.

For a purified input x at the chosen stop, let p be the success probability and y its normalized successful part if p>0. This projection is only in the proof. Write H=(U+U†)/2 and B=.4I+.6H. Then ‖Bx‖²=.34+.48a+.18b. Cauchy–Schwarz for the positive form I−H gives

    √p = |⟨y,x⟩| ≤ ‖Bx‖ + .6 √[(1−a)(1−⟨y,Hy⟩)]
       < √.376 + .6 √.016 < √.48.

In a direct comparison insert an upper bound for .34+.48a+.18b and a lower bound for a. Absolute sign errors e cost .66e on the first bound and e on the second, including phase and calibration errors. Terminal misclassification is separate. The stated probabilities are predictions, without a claim of achieved precision.

## Certifying the two bounds

**Touching.** Use the [three-rank propagation](fragment_flight.md), keeping all charge orders and both colour signs. Their sectors are orthogonal for every reading. In calculation only, cut off the guide outside 186…256 by replacing the two exits by electric waits. For a return over n writes let fᵢ be the restricted amplitude norm on sites where a stock can attempt a cut exit at write i, just before it. Let gᵢ be the analogous norm propagating the final launch vector backwards to just after i. Each matching has a real symmetric generator, so reverse order on conjugated inputs suffices.

The return amplitude error is at most

    2 Σᵢ fᵢ gᵢ + 4 Σᵢ<ⱼ fᵢ gⱼ .

Indeed telescope in the first changed visit. In the remaining evolution telescope in the last changed visit, retaining full evolution in between. Each changed factor is a difference of unitaries of norm at most two. On the restricted input or output it vanishes if the active boundary sites are empty. This pays for every possible return through the omitted region. The receipt gives the nominal two real parts and absolute allowances, each row in order of the table, even sector then odd.

**Separated.** The [electric slopes](fringe_gap.md#1--bound-on-the-whole-accepted-space) force order C,L,C in this window. Solve the integer price equation for every allowed triple. Compare with the product of independent one-charge propagators at slopes 5,−21,9 in rungs and common constant 5601. Embed ordered product words as physical words and send all other words to zero. This map is a contraction.

At each sweep start j=0…96, truncate each independent propagator from the guarded input interval by deleting entries farther than 42 sites from their input. Sum the Frobenius norms of the deleted entries over all j and all ranks. The calculation gives less than .002 at every starting offset, including errors. The truncated product gives spacings at least 100−2·42=16. Even seven inward moves on each side cannot produce a shared contact. Thus the next physical sweep on that product equals the embedded independent sweep. The sum of operator errors in replacing the products at the sweep starts is at most exp(.002)−1, by expanding the three factors around the exact contractions. Telescoping the sweep differences costs at most twice this amount, with full interaction and wall returns wherever it matters.

For the untruncated independent product with the same compensation, compress to the accepted layouts. The Hermitian part has diagonal minus absolute off-diagonal row sum above .985 in all seven schedules. Hence on that space ‖(U−I)y‖ is at most √.030 + 2(exp(.002)−1) after allowing for interaction. Half its square is below .016, as required.

**Arithmetic.** Use binary64 at rounding unit ≤2⁻⁵². The [interval checks](test_fragment_flight.py) bound elementary constants to 10⁻¹³. Each compiled sparse row or column involves at most three independent two-site turns, an electric phase and at most eight nonzero entries. Even allowing 10⁻¹¹ in operator norm per write for their products and dot sums gives under 2·10⁻⁸ through 1358 writes. Each edge norm uses fewer than 200000 squares, adding below 10⁻⁹. Add 10⁻⁷ per boundary norm and 10⁻⁶ to each final moment allowance.

For the independent sweeps the [interval coefficients](fringe_gap.py) agree within 10⁻¹⁵. Each elementary matrix has at most two entries per row and column. Seven updates at 10⁻¹³ per update in column norm plus multiplication by the resulting band matrix (at most 15 entries per row and column) cost below 2·10⁻¹¹ per sweep in operator norm. This uses the row and column sum bound for the band error, each entry within 7·10⁻¹³ before accumulation. The discarded norm errors cost at most 3√346 · (0+1+…+96) · 2·10⁻¹¹ < 10⁻⁵ including room for rounding the sums. In the compressed product the three operator errors add. Even converting to a row sum by √2500 and including entry products and summation gives below 10⁻⁵. The reported row floors exceed .985 by over .0001.

**Scope.** The thresholds were chosen after exploration. The 97-sweep lag came from the [independent-charge revival](triple_packet.md). The phase controls constrain a price-matched, wide interior split. Escape near a wall, [one detached charge](fragment_flight.md), other price windows, first passage and the identification or rest energy of a whole nine-stock composite remain open.

Run `python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_13.revival_gap` with the repository Python to print the receipt.
