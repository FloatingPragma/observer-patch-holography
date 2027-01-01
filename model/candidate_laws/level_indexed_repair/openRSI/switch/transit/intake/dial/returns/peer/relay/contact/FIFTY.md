# When the report from 50 gets one interval ratio right

**2a and 2b · bounded Level 202 · q97 · seed 1477.** At observer 69 two intervals can contain exactly the same entries while a proposed calibration requires the first to last twice as long. Among all eligible partners on the base trial, **only 50** reports a positive credit gain in that ratio. The same report passes all 120 forced comparisons across purchases. It fails a second comparison every time the calibration fixes that ratio.

[Purchases and timing assumption](ROUTE.md) · [Registered reports](fifty.json.gz) · [Replay and integer proof](fifty.py)

## Two short intervals and one longer test

Take menu F on opening A after observer 18's receipt 57. There are 161 purchases, of which 126 meet the [transfer conditions](ROUTE.md#second-forecast-without-timing-the-forward-payments). Use the same sixteen observers. Omit every forward delay equation on 170 → 131 → 96 → 69. Elsewhere assume the same positive delay between closes for the same direction, issue position and list of later payers on the retained contacts. Allow positive affine conversions of clock readings within a purchase. All statements about elapsed time below are conditional on these assumptions.

Use lifetime credits of 69 to identify endpoints. Count after the first receipt through the last. On F base both [73,75] and [82,84] contain issues to 98, 96 and 44, then receipts from 44 and 96. Reduction of the retained equations gives durations in ratio 2 to 1.

For each possible even partner reconstruct the latest credit reached at the two ends, following matched payments through the opening. We selected 50 after inspecting F base. The 120 successes include that trial. Register 50 with 69 on all 161 purchases. Both service traversals preserve the signed records and agree on the reports. At 69 the base readings are

| Credit of 69 | 59 | 62 | 73 | 75 | 82 | 84 |
|---|---:|---:|---:|---:|---:|---:|
| Latest credit of 50 | 79 | 83 | 97 | 101 | 110 | 112 |

* On all 120 purchases where the equations force doubling, 69 sees gains 4 and 2. On 95 of these the two local sequences agree entry for entry within the purchase.
* Of the remaining six eligible trials, four also give 4 and 2. Two give 5 and 2. The ratio alone cannot tell 69 whether doubling follows from the equations.
* Now use [59,62] and [62,84]. On F base the gains are 4 and 29 where the equations require 4 and 26 in units of one quarter of the first interval. **All 113** purchases where the equations force a second interval $13/2$ times the first fail this test with 50.

## Can other reports repair both ratios?

Give 69 the six counts by direction and door, and the gain of every possible even partner. Give each counter a fixed nonnegative weight. We allow all reports together, even though we register partners on separate copies with the same signed records. Allow a different unit of duration on each purchase.

Let $a,b,c,d$ denote the weighted sums for [59,62], [62,84], [73,75] and [82,84] respectively. On F base and each purchase in this table the retained equations require $a:b:c:d=4:26:4:2$ with $a>0$.

| Purchase | $i$ | $j$ | $k$ |
|---|---:|---:|---:|
| F119 | 2 | 2 | −5 |
| F17 | −1 | 18 | 0 |
| F176 | −2 | −8 | 0 |
| F178 | 0 | 10 | −3 |

For each counter alone the replay verifies the integer inequality

$$
a_{119}+\sum_{u\ \mathrm{in\ table}}
\big[i_u(4b_u-26a_u)+j_u(4c_u-4a_u)+k_u(4d_u-2a_u)\big]\le 0 .
$$

An unreached partner contributes zero. Nonnegative sums preserve this inequality. If the timer worked on all four purchases, the three differences in each row would vanish, leaving $a_{119}\le 0$. This contradicts a positive first duration.

**A control selected after inspection.** Give the gains reported by 100, 12, 178 and 182 weights 20, 87, 10 and 17 respectively. They give $(576,3744,576,288)$ on F base and the first three rows, exactly in proportion. On F178 they give $(586,3741,495,339)$. The replay checks all twenty registrations against the reconstruction in both traversals.

This excludes fixed nonnegative sums of these counts. A clock using the order of arrivals or memory of an earlier report remains open. An independent comparison would time [59,62] and [62,84] on F base, where the two predictions already differ. No row grade changes.

Run `python3 -IBS fifty.py` here. To repeat registration in the reference environment use `python3 -IB fifty.py --acquire`.
