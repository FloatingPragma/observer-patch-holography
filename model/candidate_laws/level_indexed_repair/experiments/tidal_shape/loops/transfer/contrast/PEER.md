# Can the other payer time the meeting?

**2a and 2b · level-indexed repair v0.1 · bounded Level 202 · seed 1477.** At observer 81 two payments from 54 arrive in company with 112. Use the same ordered pair both times. On eleven new purchases, matches in the payment past of the second launch at 54 imply a duration ratio of **35/8 or 36/8** under repeatable directed delays. The calculation uses no timing equation involving 81 or 112. Five of those eleven ratios survive the specified changes of handling. None survives all the exclusions below. Independent clock rates, a physical duration scale and the final law remain open.

## A difference between two timing questions

The [three-observer comparison](ORDER.md) tests whether the same signed entries predict a later payer and a duration ratio, including corrections for the entire ordered intake.

Start with the 77 [paired purchases](MEETING.md) on A. Use the copy where 233 asks for two units upon receipt 5. Observer 81 takes a payment from 112 at receipt 49 and another in the predicted intake at 50, 51 or 52. With [signed adjustments for intake width](HANDLING.md), the full matched payments fix the span between those closes in just three cases. It is five reference rounds for extra buyers 31 and 50, six for 50 and 71 or 71 and 71.

In these three cases the launches at 112 are closes 34 and 37. The intervals at the sender and receiver agree under the delay rule. Delete just the timing equation for the last payment from 112 to 81. In every case the interval at 81 remains fixed and the one at 112 is free, even under the stricter directed rule. A calculation timed this way at 112 would reuse the arrival it was meant to check.

## A comparison outside the receiving pair

Use only the ordinary books to select a forecast of 54 then 112 at 81[51]. Check the changed books for two matches. At 54 each launch follows a single receipt from 75. At 81 both groups receive 54 then 112 in that order.

| Launch | Arrival |
|---|---|
| 54[55] | 81[34] |
| 54[79] | 81[51] |

Call the interval at 54 from 55 to 63 $E$, and from 55 to 79 $T$. Close 63 also takes a single receipt from 75. Compare the matched first-service payments in the past of 54[79] after removing every timing equation touching 81 or 112. The selection of the past uses the full signed order. These are retrospective comparisons of books.

With a separate positive duration for each directed contact, constant on its selected uses, write $R$ for the sum in the two directions on 0–5 in this purchase. A second calculation allows signed adjustments at each end by intake width. The delays for the transfer from 54 to 81 cancel on subtraction provided these two particular delays agree, including handling. Number receipt groups at 14 from zero after the marked purchase. Let $g$ be the group reported to 233[5] over 81 handoffs on the ordinary copy. The prediction in comparable units is

$$
\frac{[34,51]_{81}}{E}=\frac{T}{E}=\frac{g+23}{8}.
$$

The middle ratio can be tested on a single clock at 54. Comparing 81 and 54 also needs a measured relative rate. If the second transfer delay differs from the first by $\delta$, the first ratio changes by $\delta/E$. Thus the 35/8 and 36/8 predictions stay disjoint for absolute errors strictly below $1/16$ each, including transfer, calibration and reading errors. No bound of that size has been measured here.

## Why count groups?

The first group at 14 reaches 81[34] in 41 first-service handoffs. The group numbered $g$ reaches 233[5] in 81. From there the new response takes six more to reach 81[51]. Consecutive groups through $g$ are two [service counts](../../../../../openRSI/switch/transit/intake/dial/returns/chain/README.md) apart on the selected books. These are checked premises. Subtract the counts of the two arrivals.

$$
D(81[51])-D(81[34]) = 2g + 81 + 6 - 41 = 2(g+23).
$$

On these same books $D(54[63])-D(54[55])=16$. This explains a ratio of counts. To test its interpretation as a duration ratio, eliminate the directed delays around every loop of the selected matches at and before 54[79]. The [reader](peer.py) tests $E=8R$ and $T=(g+23)R$ separately in each purchase. Repeat with signed adjustments. The widths at all three endpoints are one, so the receiving adjustments cancel. For the further exclusion of 14, also test $8T-(g+23)E=0$ directly in case neither individual interval is determined.

These are exact linear implications under the stated delay hypotheses. The equal-delay assignment extends to all signed entries with strict order. When a linear equality is free, a sufficiently small perturbation in a solution direction preserves positivity and the finitely many strict inequalities while changing that equality. This proves ambiguity without specifying the full range of possible readings.

## What transferred?

The [test plan](TRANSFER_PLAN.md) records two changes of forecast. On A the raw marks 187 and 190 at 14 correspond to 35 and 36 rounds. On B this table misses ten of seventeen, scoring **7 of 17** against a best constant of eight. Two cases give 182 and 33 rounds, eight give 184 and 34 rounds. Counting groups recovers them retrospectively.

| Purchases | Selected | Long spans in rounds (frequency) | Raw table | Group rule | Signed handling | Also omit 14 |
|---|---:|---|---:|---:|---:|---:|
| Original A | 20 of 77 | 35 (7), 36 (13) | 20 | 20 | 13 | 3 |
| Earlier B | 17 of 81 | 33 (2), 34 (8), 35 (7) | 7 | 17 | 6 | 1 |
| [New A with 46](peer.json.gz) | 11 of 45 | 35 (6), 36 (5) | 11 | 11 | 5 | 0 |
| [New A with 5 and 31](challenge.json.gz) | 0 of 45 | No eligible comparison | — | — | — | — |

The two forecast columns score the directed calculation. The last two columns count ratios still determined as the hypotheses weaken. Every selected case has the same eight-round reference under signed handling before removing 14. The four surviving comparisons after that removal are A with 31 and 31, 31 and 71, or 46 and 50, and B with 31, 46 and 50. The ordinary source report from 14 still selects the prediction. Excluding its timing equations does not remove its influence on the traffic.

On the first new menu both rules beat the best constant of six. They make identical predictions there. On the second menu every changed copy closes at 52, with 112 alone in 33 cases and 108 then 112 in twelve. The [meeting rule](MEETING.md) gives the correct payers and close in all 90 new comparisons. The new data do not distinguish the timing forecasts. The calculation offers no measured proper time or gravitational source.

Run **python -IBS peer.py** here for all four menus and **python -IB meeting_native.py** with native dependencies for both traversal orders. The test complements the [other route through 96](../../../../../openRSI/switch/transit/intake/dial/returns/peer/outer/README.md). Each uses its own purchase and its own calibration.
