# One extra case changes the seventh receipt prediction

**2b · bounded Level 202 opening 1486.** Keep the [six-bit memory](SIX_BITS.md) and the [eight preparations and clock comparison](REFIT_EIGHT.md). At 40 distinguish just **one more word**, 110110 before phase zero. A refit then attains the absolute square-root periods on all eight, including $\sqrt{153/150}$ on the eighth. All delivered comparisons and registered clearance orders fit at both priorities. The [obstruction](REFIT_EIGHT.md) shows that one extra slot is minimal among refinements of this table with the three phase slots at 19 unchanged in form.

The refit changes what a [separate timer at 40](RELAY_DATES.md#one-test-inside-a-purchase-at-40) would have to show. On row 4 receipt 7 now lies approximately **halfway** from receipt 6 to 8. On row 7 its fraction is about 14.7%. The [earlier fit](SIX_BITS.md) gives 1.77% and 3.35% respectively. A timer independent of the messages could test this difference. The records establish order, leaving the elapsed fractions open.

[Exact replay](one_more_price.py) · [Seven preparations with 104 purchases](seven.json.gz) · [Eighth with six purchases](six_cuts.json.gz)

The extra slot reuses the phase zero price for suffix 00. This is a distinction between histories. The number of distinct numerical durations need not increase. [Full-menu limits](PRICE_RANK.md#can-a-timer-remember-its-way-out) still apply.

## A construction

Use units of $10^{-9}$ of each station's own period on row 1 and write $N=10^9$. Set 19's phase 1 and 2 prices to 912471 and phase 0 to $N/66-2(912471)$. At 40 start with the following prices before the exact correction below. Apply an exception to the preceding six bits before appending the new bit. Maintain the seed and updates of the original table.

| Ending phase | 00 | 01 | 10 | 11 | Exception |
|---|---:|---:|---:|---:|---|
| 0 | 912471 | 13776949 | 9397098 | 14845392 | 110110 costs 912471 |
| 1 | 912471 | 7929997 | 912471 | 10734571 | 010111 costs 10631481 |
| 2 | 912471 | 5292321 | 6073299 | 18842483 | |

In row order use offsets for the first receipt at 40 of $(2321127,9171,9171,6460357,6460357,6460357,6460357,1327505)$. In the comparison set the first receipt at 19 to zero and multiply that station's intervals by $\sqrt{R/150}$ as before.

For the correction, take the five distinct vectors of slot counts on rows 1, 2, 4, 7 and 8. Apply the five equations requiring the sum of each row's prices over a period to equal $N\sqrt{R/150}$. Solve for five entries only, leaving every other price unchanged. In order these entries are phase 0 with suffix 11, phase 1 with suffixes 00, 10 and 11, then the 010111 exception. The [reader](one_more_price.py) verifies an exact inverse of the five-column count matrix. Its maximum absolute row sum is below four. The five initial sums miss by less than 30 each. Hence each price changes by less than 120, preserving positivity.

The slot words repeat throughout the books. In particular the extra word occurs three times per period on each original preparation and nine times on the eighth. Exact periods rule out accumulated drift. Enclosing every price by the initial value plus or minus 120 leaves over 850000 units in every carried comparison within a purchase and between the latest final receipt and earliest next first receipt. For the timer fractions the gap ending at 7 uses the corrected phase 1 suffix 10. The next gap uses phase 2 suffix 00 on row 4 and 01 on row 7. Even allowing the full 120 correction, the fractions lie in 49.99% to 50.01% and 14.70% to 14.71%, respectively.

Run **python3 -IBS one_more_price.py** beside **transfer_eight.py**.
