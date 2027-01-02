# One posting predicts an earlier echo at fixed listener dates

**2a and 2b · OW-26 and OW-27.** Observer 4429 looks at its **sixth posting**. A receipt predicts that 4433 will hear a marked return before sending the same mark to 4642 a second time. An issue predicts the reverse order. The four pilot dates at 4224 and 4228 are identical in both cases. The predictor is in the payment past of the first marked send to 4642.

[Forecast](SIDE_ECHO_PLAN.md) · [Native acquisition](acquire_side_echo.py) · [Records](side_echo.json.bz2) · [Proof and checks](side_echo.py) · [Pilot dates](TWO_POSTINGS.md)

## The direct comparison

Use the [listener preparation](LISTENER.md), bounded Level 202, seed 1477 and placement 474962, low then twenty common units. Give one unit to 4232 or one to 4640. Neither purchase issues anything. Also test no purchase. Give 4025 a launch grant of **31**, then repeat with 60. Keep the first twenty triples of issues there, including the last intake. Count postings locally from launch.

Both 4433 and 4437 first get bit 16 from 4646. At 4433 the first two sends carrying it to 4642 are postings **24 and 30**. The table gives the first return of that bit from 4642. The pilot dates are the ordinals of 4025 payments in the selected intakes at 4224 and 4228.

| Vacancy filled | 4429 posting 6 | 4433 return | 4224 pilot dates | 4228 pilot dates |
|---|---|---|---|---|
| None or 4232 | Issue | 31 | 10, 14 | 9, 18 |
| 4640 | Receipt | 27 or 28 on reversed priority | 10, 14 | 9, 18 |

The equal-cost arms agree in every signed contact and mark at 4433 before the earlier return. At 4642 the first difference is posting 15, or 16 with priority reversed. The words at 4433 agree in full between blank and 4232. The predictor at 4429 was found afterwards. Following local predecessors and matched payments back from 4433's posting 24 reaches at least six postings at 4429. The prediction is available by comparing books. It does not require 4433 to have decoded 4429's book in advance.

## Where the time can change

Start at 4433's posting 24. Follow the matched receipt and the first issue after that receipt at each relay. On 4640 the chain is

$$
4433\to4642\to4429\to4642\to4861\to4642\to4433.
$$

On blank and 4232 insert **two round trips** after reaching 4429,

$$
4429\to4220\to4429\to4640\to4429 .
$$

All these payments carry bit 16. At 4642 both arms have the **same three outgoing contacts**, to 4429, 4861 and 4433, from its receipt at posting 11 through its return issue. Counting these three issues alone misses the difference. On the longer chain, the second marked issue from 4433 also enters the return's past. There can be several marked predecessors of a send.

Assume one date per enabled intake and its immediate issues, with fixed positive durations per directed payment across the two trials. By adding the durations along these particular chains the difference between the return intervals equals the sum of the four extra durations. It is strictly positive. This needs neither reciprocal durations nor a regular pilot. Without the date grouping, intervening handling times enter the sum as well. The observed order at 4433 still holds.

With a regular pilot at 4025, [the grouped equations](SUPPLIER_DATES.md#what-the-data-force-conditionally) force **five versus three turns** between the first send and the return at 4433, of which **four versus two** are between receipt and return issue at 4642. The remaining round trip across the 4433–4642 contact costs one turn. Exact elimination on each trial gives those totals even fitting directed prices separately. A half turn per payment is a simultaneous witness.

**Which new comparison is needed?** With prices and pilot period shared, all eight earlier [loads](listener.json.bz2) together at both priorities still leave the shorter chain's price variable. Even retaining every equality of the half-turn witness, its linear form has nonzero remainder. A sufficiently small change along the free direction preserves positivity and the strict orders. The long chain and the outer round trip are already priced. Now use just blank at ordinary priority and one new equality. On 4640 the receipts from 4642 and 4646 at 4433's postings **27 and 28** occur in the same enabled intake. Add their equality of dates to the earlier equations. The short chain, the outer trip and the two extra trips together have zero remainders, giving 3, 1 and 2 respectively. The extra premise is an operational grouping. [Unequal physical admission times](SUPPLIER_TRANSFER.md#limits-of-the-physical-reading) could survive it.

## Deriving the regular pilot and its common unit

Following the gravity team's suggestion to free the pilot dates, give each of the $n$ successive triples of 4025 its own unknown date $t_j$, starting at $j=0$. Set only $t_0=0$ on this book. Assume one date per triple, with the corresponding intake, and the enabled-intake grouping and positive fixed directed prices above. Leave a possibly blocked first receipt at a vacancy separate. **Do not require any period or common unit of elapsed time as input.** Write $p_{uv}$ for the price from $u$ to $v$. The equations imply

$$
 t_j=j\big(p_{4025,4224}+p_{4224,4025}\big),\qquad 0\le j<n.
$$

Thus each interval is the price of the same round trip. When these two prices transfer, so does the period. Each book can have its own origin.

Here is the finite proof. In half turns the witness sets $p=1$ and $t_j=2j$. Put an independent variable on every price deviation and every $t_j-2j$ for $j>0$. Recursing through matched payments gives each receipt the date of the issue plus the directed price. A nonpilot issue takes the date of the preceding posting. At 4025 use the free date of that triple. Require equality of adjacent dates within each enabled group. The witness satisfies these equations and local ordering. The remaining linear equations are homogeneous. Reduce each proposed identity for the deviations against their rows over the rationals. Every remainder is zero. This uses the witness to subtract a solution and places no restriction on the deviations. In particular it does not interpolate across triples without a direct return.

The [reader](side_echo.py) omits the equality rows **at** 4433, 4437, 4646, 4865, 4642, 4429, 4640, 4220 and 4861. Recursion still uses matched ancestors and the issue rule there. It checks every one of the 19 intervals separately on all 256 loads at both priorities and all 29 intervals on each arm and priority of [571332](TWO_ORDERS.md) and [533557](FIXED_SUPPLIERS.md). These are within-book deductions. The [transfer calculation](SUPPLIER_TRANSFER.md) can then use that period under shared prices. Its reduced counts of calibration equations are conditional on the period.

This closes the equal-period premise on these records **within the grouped contact model**. Splitting the group into travel and processing, or allowing a directed price to change with the load or the history of a station, can change the physical interpretation. The theorem supplies neither an SI second nor the relation of this clock to a freely moving body.

## Which copies teach the junction something new?

The following statements allow every subset of the 59 vacancies. Call 4230, 4646, 4650 the three choices A, B, C. Take the first incoming payment carrying a specified bit through 4642 to 4433, or through 4650 to 4437. At each sender follow **every earlier receipt** of the bit, matched to its send. Stop at the original source. A bypass means that some carrying path avoids the receiving junction until the final payment.

* For bit **16** from 5088 there is never a bypass at either junction. Each one first gets the mark from 4646 and issues at least once before the side return.
* Even the **particular first marked send from 4646** into 4433 is on every carrying path to its side return exactly when at least one of A, B, C or 4640 was filled. At 4437 this holds exactly when C was filled or neither A nor B was filled. An earlier visit to a junction can thus be compulsory even if one particular incoming payment is avoidable.
* For bit **8** from 5084, the path through 4642 always admits a bypass. Through 4650 a bypass exists exactly when C was filled and neither A nor B was. This tests whether the search can distinguish the cases.

## Exhaustion and replay

[Prefix monotonicity](TWO_POSTINGS.md#why-the-finite-check-covers-every-load) puts the earliest possible contacts on the fully loaded trial at fixed full triples. Of the 59 vacancies only 4230, 4232, 4236, 4640, 4646, 4650, 4652 and 4654 receive by twenty triples there. Thus no other vacancy can affect the records in that window. Over the 256 subsets the maximum issues at 4025 less preceding receipts is 29 on 64, 30 on 176 and 31 on 16. Every grant of at least 31 supplies that window.

The reader checks the path statements on all 256 choices. **Keeping A, B and C vacant**, it also checks the predictor, echo table, shared prefixes, two chains and calibrated totals with every other vacancy variable. The only choice that switches the stated answer on this restricted domain is 4640. The native archive covers the three specified purchases including blank, two budgets, two priorities, both traversals and muting bit 16. Muting preserves all payments and the other marks.

Run `python3 -IBS side_echo.py` and with the project environment `python3 -IB acquire_side_echo.py`. The result is an echo and a test of handling. The calibration does not establish a source of gravity or a range to freely moving matter.
