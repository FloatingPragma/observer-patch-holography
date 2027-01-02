# What the two neighbours of 4720 can settle

**2a and 2b · OW-26 and OW-27.** On untouched copies of the [520 single releases](COMMON_RATES.md), the order of eight payments between 4720 and 4509 resolves the [four-interval sign](FOUR_INTERVALS.md) even if they use different clock profiles. A second comparison with 4505 predicts a change of **more than 39% in a local ratio at 4947 and at 4726**, each with identical delivered records across the two tests. A third comparison gives a sharp lower bound on the change in a round trip. These are implications for proposed measurements. The elapsed readings still need calibration.

[Exact replay](neighbour_clocks.py) · [Paths](common_rates.json.gz) · [Full packets on the matched tests](relay_pair.json.gz) · [Two-receiver ambiguity](RELATIVE_GAIN.md)

## Which measurements enter

Use opening 1477, placement zero, bounded Level 202. Clear 8,192 each at 732 and 2124 together on stock one. Admit one grant at h on a fresh copy. The payment chain orders all subsequent receipts on that copy. Use an observer's own credit to identify a receipt. At B = 4720, starting at credit 329, let $P_h$ run from 332 to 333 and $Q_h$ from 333 to 335. We use the signed books without any further intervention.

The timing hypothesis for a pair of stations is as follows. At each, price a gap by a fixed nonzero nonnegative combination of the numbers of original receipts within each contact radius. Count the closing receipt and exclude the opening one. Each station can use its own combination, of any reach, in comparison units. Require a translation on each copy preserving the strict order of the compared events. The contact radii count reciprocal working contacts. The prices are hypotheses about elapsed intervals. No scheduler dates enter.

For two stations with cumulative readings x and y use new receipt numbers starting at one. Write

$$
 L(h,i,s,j,t)=x_s-x_i+y_j-y_t>0
$$

when the first station's i precedes the second's j and the first station's s follows the second's t. Adding the two positive gaps removes the translation. For both tables below these comparisons are **direct transfers** in opposite directions. Each row was selected after reading the archive. We verify inequalities by taking each of the 101 uniform balls separately at each station. These cover every radius on the patch. The inequalities then hold for all the stated mixtures.

## A test that can change clock weights between releases

Observer **4300** can test a weaker hypothesis. On releases 3892 and 3894 it receives exactly the same signed postings and incoming packets at each priority. So does B. Take the local ratio X at 4300 of the interval **373 to 374** divided by **371 to 373**. Allow any positive affine comparison with B on each release separately. Even B's radial profile can change arbitrarily between the two. No radial hypothesis is used at 4300.

| h | 4300's first five new receipts in chain order | B's first six |
|---:|---|---|
| 3892 | 56, 58, 60, 166, 168 | 8, 18, 52, 86, 106, 162 |
| 3894 | 2, 50, 52, 66, 154 | 6, 16, 46, 70, 98, 150 |

* On 3892 the numerator strictly contains Q and the denominator lies strictly inside P. Each ball at B gives $Q\ge2P$, hence $X_{3892}>2$.
* On 3894 the numerator lies strictly inside P and the denominator contains B's interval from 330 to 332. On every ball P is at most 8/13 of that interval. Hence $X_{3894}<8/13$.

The ratio must change by a factor **greater than 13/4**. If all four independent phase increments have relative error at most 14%, a repeating ratio gives an observed factor at most $(57/43)^2<1.8$. The prediction gives more than $(13/4)(43/57)^2>1.8$. This presupposes positive increments proportional to duration within each copy. Computing them from the repeated inputs alone would repeat X. The books establish both containments. They lack this independent phase reading.

## Four returns via 4509

Use B first and 4509 second, starting at credit 345 there. Form

$$
 S=425P_{3142}+448P_{4949}-179P_{3697}-791P_{4728}
$$

and use the same four terms with positive signs for T. **$125S>T$.** The weighted sum of L below is a lower bound on $125S-T$.

| h | i | s | j | t | Weight |
|---:|---:|---:|---:|---:|---:|
| 3142 | 3 | 4 | 2 | 4 | 46473 |
| 4501 | 6 | 1 | 6 | 1 | 17903 |
| 4716 | 6 | 2 | 6 | 1 | 176 |
| 4947 | 3 | 7 | 2 | 7 | 7438 |

Subtract the sum. The smallest remaining coefficients are 2 at B and 2 at 4509. Thus the sign survives relative error through 1/125 per reading. Release 3142 contributes order to the comparison. We use no measured durations to fit it.

Every ball at B through radius 13 gives negative S. Radius **14 is necessary and sufficient at B for this pair**. For sufficiency take $4N_7+301N_{14}$ at B and $307N_{13}$ at 4509, with $N_r$ the uniform count. The minimum width of the allowed translation intervals is 66 on all 520 releases. With only 5170 and B, the [earlier short profiles](COMMON_RATES.md#how-far-must-the-comparison-reach) instead give $S=-3418841$. Adding the observed orders at a neighbouring receiver has real force. There is no claim that every extra station must use this clock family. A simultaneous fit for all stations exists by counting all receipts in each observer's comparison, a calculation across books.

## A ratio on two other observers' clocks

Now use B first and 4505 second, starting at credit 367 there. Their four comparisons below use **none** of 3142, 5873, 4949, 3697 or 4728 for calibration. Their weighted sum is bounded above by $30P_{3142}-50P_{5873}$. The smallest remaining coefficients are 5 at B and 12 at 4505.

| h | i | s | j | t | Weight |
|---:|---:|---:|---:|---:|---:|
| 3321 | 1 | 5 | 1 | 6 | 15 |
| 3323 | 1 | 5 | 1 | 6 | 60 |
| 4511 | 7 | 2 | 7 | 3 | 26 |
| 5638 | 4 | 2 | 4 | 3 | 104 |

Consequently $P_{3142}/P_{5873}>5/3$. Every ball at B also gives $31Q_{3142}\le37Q_{5873}$. To transfer this prediction use either witness W in the table. At W divide the gap from its second to its third new receipt by that from its third to its fifth. Call the result R. The absolute credits are 230, 231, 233 at 4947 and 279, 280, 282 at 4726.

| h | Positions of the three marks at B | At 4947 | At 4726 |
|---:|---|---|---|
| 3142 | 68, 210, 284 | 55, 259, 271 | 54, 266, 270 |
| 5873 | 39, 83, 145 | 44, 66, 150 | 43, 73, 149 |

These positions identify order only. On 3142 the numerator strictly contains P and the denominator lies strictly inside Q. Both containments reverse on 5873. A positive affine comparison of W with B, allowed a **fresh gain and origin on each copy**, implies

$$
 \frac{R_{3142}}{R_{5873}}>
 \frac{P_{3142}}{P_{5873}}\frac{Q_{5873}}{Q_{3142}}>
 \frac{155}{111}.
$$

No radial profile at W is needed. At each priority, W has the same signed history and the same incoming packets before discard across the two releases. B and 4505 do too. A deterministic duration assigned from W's own delivered inputs alone would repeat its ratio and fail. An independent transition giving unwrapped phase increments proportional to local duration within each copy could test the prediction. Its rate can differ between copies. Neither transition nor its response has been supplied by these books.

**A test at 4% precision.** Take four positive increments at either witness with relative error at most 4% each. If the true ratio repeats, the observed ratio of ratios is at most $(13/12)^2<1.18$. Under the prediction it exceeds $(155/111)(12/13)^2>1.18$. This uses the same units for both increments within a release and requires no conversion between the witnesses.

## How much can collection and service hide?

Use only the original pair 5170 first and B second with independent profiles. The following strict bound is sharp.

$$
12820 P_{4949}-13679 P_{4728}
\ \ge\ 836 L(5401,1,5,1,6)+3080 L(5632,7,5,7,6)>0 .
$$

Here L uses ordered receipts, without the direct contact restriction. The minimum residual on both sets of balls is zero. On the 520 comparisons take $18901N_8+69N_{11}$ at 5170 and $21700N_5+588N_6$ at B. This gives equality on the left with nonnegative translation widths, some zero. Adding the same arbitrarily small positive multiple of $N_{15}$ at both gives strict widths by the [existing fit](COMMON_RATES.md). Hence the ratio can approach $13679/12820$ from above.

On both copies B's credit 332 pays 4509 at 347 and 4509's 349 pays B at 333. The full delivered histories agree across these copies at both stations. In B units write $P_h=D_h+J_h$, where D is the intervening interval at 4509 and J sums the two remaining gaps, including handling. With stable relative gain, if J repeats then D must increase by over 6.7% from 4728 to 4949. If D repeats, J must increase by more than $859P_{4728}/12820$. The split still requires a separate observation. There is no identification of the difference with gravitational delay.

Run **python3 -IBS neighbour_clocks.py** for the exact coefficients, witnesses, packet comparisons and nesting. The underlying acquisitions and chain checks are described in [Common rates](COMMON_RATES.md) and [Relay pair](RELAY_PAIR.md). The comparisons do not establish physical clock rates, ranges, free acceleration or a bent ray. These preparations are separate from the stored work tests.
