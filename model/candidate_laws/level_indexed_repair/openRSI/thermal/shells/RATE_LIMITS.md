# Two purchases rule out a linear clock comparison

**2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** One purchase on all seven settings admits the linear conversion. **Two purchases on just rows 1 and 6 exclude it.** This uses only local order and the marks carried by actual payments. The two observers need no synchronized origins, clearance reports or upper bound on waits. The conclusion concerns the clock family below. A [square-root ratio](WHOLE_HOLD.md) survives all 104 purchases in the same family when only these order comparisons are used.

[Seven preparations](SEVEN_PLAN.md) · [Signed records](seven.json.gz) · [Integer replay](rate_limits.py) · [First boundary](ONE_BOUNDARY.md)

## What is assumed?

Use the two receipt clocks of 19 and 40. Command, route and shift zero, thresholds 113 and 118, both priorities separately. From first clearance keep counting receipts across purchases. Assign each gap a positive duration determined by two observations at that station. Which phase of the three-door cycle ended the gap? How much did the mark of the other station advance? Keep a separate table at each station, fixed across the tested trials. It also prices the gap across a cut.

Let $a_i,b_j$ date receipts i at 19 and j at 40 in 19's units, after a stationary translation of 40's intervals. Set the conversion multiplier on row 1 to one by choice of units. Call the multiplier on row 6 z. Each row allows an arbitrary offset. On both rows 19 gets 198 receipts per purchase. Observer 40 gets R equal to 150 and 144 respectively. Linear conversion proposes $z=150/144=25/24$.

## Nine inequalities

Each triple $(i,j,w)$ gives $w(a_i-b_j)>0$ from the mark at 19 if w is positive, or from the mark at 40 if negative. Check the following nine marks within the first two purchases.

| Row | Triples |
|---|---|
| 1 | (28,22,4), (71,43,30), (392,300,−34) |
| 6 | (366,274,25), (373,277,6), (392,286,15), (77,43,−23), (191,142,−10), (197,145,−13) |

The weights sum to zero separately on each row. Negate the sum of inequalities and collect gap counts. Write p and r for the six durations at 19 and 40, in order of ending receipt modulo three from 0 to 2 and within each phase mark advances 0 then 3. The first exceptional jump of two cancels. The negative sum is

$$
(0,0,23,2,1,34)\cdot p+
\big[z(230,2606,2407,429,2254,582)
-(238,2714,2472,446,2346,606)\big]\cdot r <0.
$$

Thus $z<1357/1303<25/24$. For a first-purchase control use $p=(20,44,11,32,11,23)$ and $r=(11,43,11,37,11,52)$. Price the initial jump of two at 11. Set $a_1=0$ and $b_1$ in row order to $11,-43,-43,-66,-66,-64,-51$. Multiplying 40's gaps by $150/R$ passes every delivered mark. This proves minimality in whole purchases on this menu.

## Longer records and error

The replay gives the full integer lists, selected after inspecting the histories. Each uses the same sum as above.

* **Individual errors.** On rows 1 and 6 the nine comparisons in `ROBUST` exclude $z=25/24$ even if every gap may vary separately by up to **0.25%** of its table value. The cumulative coefficients of individual gaps at 19 are nonnegative on row 1 and nonpositive on row 6 in the negated sum. At 40 the signs reverse. Give every positive term weight 399 and every negative one 401, in units of 1/400. All coefficients remain nonnegative. This test fixes the rate contrast, allowing error in the gaps.
* **Pooled comparison.** If rows 4, 6 and 7 all have the same z and the prices are exact, the ten comparisons in `POOL` require $z<786762/769099<1.023$. In particular a power law $z=(25/24)^p$ requires $p<0.557$. An [optical measurement](RAY_CHOICE.md) could test the same contrast. The pooling hypothesis is additional.

## Every one of the 103 returns

Keep exact prices, the pooled assumptions and $z\ge127125/124558$. This includes $\sqrt{25/24}$. On row 1 let $i=198k,\ j=150k+1$ at boundary k. For **every** k from 1 to 103,

$$
0<b_j-a_{i-1}<\tfrac25(a_i-a_{i-1}).
$$

The delivered mark at j gives the lower bound. The [ten comparisons](ONE_BOUNDARY.md) give the upper bound at 1. At 103, subtract the positive sum in `LAST` from $1511(2a_i+3a_{i-1}-5b_j)$. Origins cancel and the remaining gap coefficients are nonnegative. Between these two tests the left side of the displayed bound is affine in k and the right side constant. The replay checks the repeated price keys and the same signed route at every cut.

After receipt $i-1$ observer 19 sends to 8. Observer 8 sends the reply that reaches 19 at i. A path from the reply issue through 21, 38 and 23 reaches 40 at j. Thus the [extra delay on the direct return](ONE_BOUNDARY.md#an-extra-delay-on-the-direct-return) is required 103 times. A prompt reciprocal flight cannot fit. If the free flight is reciprocal, over a third of each return duration must be additional delay. Treating the laboratory clearance as an extra order instead rejects these clocks outright.

**Independent test at 8.** At each repeat use 8's committed intakes ending at local postings 1083 and 1086 within the purchase. The first contains 19's payment, the second ends before 8 sends the direct reply. Let U be the elapsed interval on 8's independently calibrated clock and T the gap $a_i-a_{i-1}$ at 19. In a common stationary band with causal signals, let D be a lower bound in 19's units on travel from 19 to 8 and then to 40, excluding U. The necessary reading is

$$
D+(F_{19}/F_8)U < 2T/5.
$$

For example each radial leg contributes $F_{19}|\int dr/F^2|$ between its two radii if all travel stays in the measured static band. Angular detours increase the time. The [optical test](RAY_CHOICE.md) can supply the ratios without fitting the waits. Allow all other handling times to be nonnegative. Where $J_{19}=(1-P_{19})h_{19}^2$ is the initial inward fractional areal acceleration, a nonzero release must satisfy

$$
 |J_{19}|T^2>\tfrac{25}{4}|1-P_{19}|\,h_{19}^2[D+(F_{19}/F_8)U]^2 .
$$

These are tests of measured durations and propagation in the proposed description. The records alone give no positive lower bound on U in physical units, optical distance, release acceleration or gravitational coupling.

Run `python3 -IBS rate_limits.py`.
