# Two ways to delay a return

**2a and 2b · OW-26 and OW-27.** Observer 3251 can pair the [two messages](PAIR_MARK.md) in a single intake. Moving a purchase past one recorded issue changes which paths give a pair. A second observer can reproduce the change. Combining both interventions gives a further test.

**Timing result.** If the two changes add, whole path durations transfer and paired arrivals have a common effective date, the increase from the short to the middle interval is **twice** the increase from the middle to the long interval. Each intervention can have its own delay, even at different settings. No time per payment is prescribed.

[First forecast](RETURN_DIFFERENCE_PLAN.md) · [Records](return_difference.json.gz) · [Follow-up forecast](LAG_CYCLE_PLAN.md) · [New records](lag_cycle.json.gz) · [Acquisition](acquire_pair_mark.py) · [Replay](return_difference.py)

## What the observers do

Use 1477 low and the twenty common grants on the bounded Level 202 opening, placement 496677 with the fifth source on. Test blank and donors 4230, 3633, 1350 and 1852. At 3251 start on receipt 18. Read the replies before the next issue. A pair means two replies there, in opposite orders at opposite priorities. Only the main reply from 3434 brings the fifth bit.

In the [reference program](SECOND_PAYMENT_PLAN.md) observer 3432 buys on receipt 11. For the first change, buy just after paying 3251 instead. The second issue toward 3249 now goes later. For the other change, on reference 4 or 6 have 3249 defer its purchase until just after it pays 3070. On reference 8 have 3070 defer until just after paying 2899. Keep the same amounts. Route numbers count transfers.

| Main path | Preparation | Immediate reference giving a pair | Defer only at 3432 | Defer only at the other observer | Defer at both |
|---|---|---:|---:|---:|---:|
| 4 | 1350 or 1852 | 4 | — | — | — |
| 6 | Blank or 4230 with one extra at 3253 | 6 | 4 | 4 | — |
| 8 | 3633 | 8 | 6 | 6 | 4 |
| 10 | Blank or 4230 | 10 | 8 | 8 | 6 |

The six-transfer path is an **active control**. When 3434 pays 3253, the latter buys one extra and pays both 3436 and 3074. The payment back from 3436 lets 3253 send the fifth bit to 3434 at credit **23** instead of **24**. In every case 3434 receives it at 17 and 3251 at 19 or 20. In a pair, reversed priority puts the main reply first at credit 19 as on the untreated copy. Ordinary priority puts it at 20. Transfer to the untreated endpoint is a stronger demand in that case.

Per priority the first 56 trials give 29 main alone, 15 reference alone and 12 pairs, covering seven distinct pairings. In the 42 follow-ups we get 27, 7 and 8 respectively, covering five more. Moving a single deferral to the other observer reproduces all 21 first answers and even the first five postings at 3251. Both traversals agree. The replay checks the reference contacts and main path through their replies. The extra receipt at 2901 on immediate 4 against main 10 affects the losing path, outside the pairs.

## Which durations fit?

Use 3251's comparison units at a fixed priority. Let $M_i$ be the duration from credit 18 to the main reply, including handling. Assume the same $M_i$ when the other arm changes. For reference setting $j$ use $R_j$ for the immediate response and $d_j,e_j$ for the two changes when made separately. Require these durations to transfer between the tested preparations, including the six-transfer control.

The first two columns of pairings alone give $M_j=R_j$ and $M_{j+2}=R_j+d_j$ for $j=4,6,8$. A uniform positive $d_j$ would suffice for the ratio. The follow-up replaces that assumption. For **each of 4 and 6** we have all four comparisons. Reading a pair as a common effective date and adding the two changes gives

$$
 M_j=R_j, \quad M_{j+2}=R_j+d_j=R_j+e_j,\quad
 M_{j+4}=R_j+d_j+e_j .
$$

Eliminate the reference durations. Each triple has zero second difference. The triples overlap in two entries, so the successive increments all equal some $L$. Their order requires a positive increment for a strictly ordered detector. Consequently

$$
 M_8-M_4=2L,\qquad M_{10}-M_8=L .
$$

Only differences are fixed. Applying this result to the untreated first gaps requires unchanged start handling, duration through 3434 and receiver calibration on removing the reference. Under reversed priority the twenty pairs leave the main reply first at 19. For the untreated comparisons the relevant prefixes at 3251 and along each main path agree through the last action needed at each station. A duration fixed by these signed prefixes suffices for the transfer. Six is an active intermediate setting, with no untreated gap to transfer. The [wait control](LOOP_WAITS.md) shows what the untreated contacts alone allow.

**Resolution.** Bound the total error in each of the four paired equations by $a$ and the interaction of the two changes by $b$. Adding the end equations and subtracting both middle ones bounds each second difference by $4a+b$. With $D_j=M_{j+2}-M_j$, the discrepancy $|(M_8-M_4)-2(M_{10}-M_8)|=|(D_4-D_6)+2(D_6-D_8)|$ is at most $12a+3b$. The records supply no independent numerical bound on either error.

**Control.** Let the main and immediate reference lists both be 2, 3, 4, 6 in order. Make either change alone give the next entry and both give the entry after that, extending the list by 7. All orders and pairs still fit. At setting 6 the two single increases of one combine to give three. The two increases between the untreated classes are now equal. Thus even moving the purchase and combining the delays cannot prove additivity from order alone. Any strictly increasing conversion of the arrival dates preserves every order and pair. More comparisons of that kind cannot test the sum.

**Matched input.** If the calibration also transfers by route across the delivered panel, the [two matched lotteries](DONOR_PRICE.md) predict a difference of about **2.639764 L** in mean first interval. Relative to route 10 each route 4 saves three lags and each route 8 saves one. The [exact calculation](donor_price.py) subtracts the weighted sums. This last comparison needs a common scale. Neither a physical light delay nor the response to a mass follows from the timing experiment alone.

## A prediction between observers without a shared clock unit

**Withhold one split.** Use the untreated labelled copies only. Index the main paths by 10, 8 and 4, for example from 4230, 3633 and 1350. At 3251 call the ratio of the two durations across credits 18, 19, 20 $X_i$. For $Y_i$ use a separate observer's corresponding ratios, either 3070 at 17, 18, 19 or 2897 at 15, 16, 17. Measure $X_{10},X_8$ and all three $Y$ values. Predict $X_4$ **before** measuring that ratio. Each ratio permits a different origin and gain, constant across its two gaps.

Take the timing result above, including transfer to the untreated first gaps, and the [additive history hypothesis](LOOP_WAITS.md#a-prediction-even-with-ordered-histories) on those unaltered chains. The [replay](return_difference.py) checks the required nesting again on placement 496677, both priorities, all 135 delivered donors and blank. It keeps the payloads in each ordered signed prefix. Thus, in common comparison units before applying local gains, the witness's first interval equals 3251's total plus a fixed offset, its second interval is fixed, and 3251's second interval agrees between 10 and 8.

Write $\lambda=X_{10}-X_8$ and $r=(Y_8-Y_4)/(Y_{10}-Y_8)$. Normalize the common second interval at 3251 on 10 and 8 to one. The increases derived under the timing assumptions above give first interval $X_8-2\lambda$ on 4. By nesting, the change in total from 4 to 8 is $r$ times the change from 8 to 10, hence $r\lambda$. Subtracting gives

$$
 X_4=\frac{X_8-2\lambda}{1+(2-r)\lambda}.
$$

The test requires $X_{10}>X_8$, $Y_{10}>Y_8$ and positive numerator and denominator. If errors leave the witness difference consistent with zero, the division is unresolved. Keep the launching worker fixed for 10 and 8. Agreement of the two witness predictions follows already from nesting. It cannot check the two-to-one increase. Unit prices per transfer illustrate the arithmetic with $r=4$, $\lambda=1/31$, giving $X_4=2/29$ or first fraction $2/31$. Those counts are a check of the formula. Independent duration readings are still missing.

Run `python3 -IBS return_difference.py` here. With law dependencies, `python3 -IB acquire_pair_mark.py --difference` and `python3 -IB acquire_pair_mark.py --cycle` repeat the acquisitions and compare their archives.
