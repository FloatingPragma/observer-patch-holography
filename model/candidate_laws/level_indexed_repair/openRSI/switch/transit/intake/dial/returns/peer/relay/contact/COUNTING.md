# The next report at 69

**2a and 2b · bounded Level 202 · q97 · seed 1477.** At the end of its sixteenth intake, observer 69 has reached lifetime credit 73 and knows that observer 96 has reached at least 67. **At the next intake close, 69 will read 71 from 96.** This prediction passed on the 126 eligible F purchases and ten further comparisons, one of them a repeat. In every eligible trial with these registrations, 69 first has the mark 71 at credit 75. Whether the intake ends there or continues to 76 can still be undecidable at the forecast.

[New records](seventeen.json.gz) · [Acquisition](seventeen.py) · [Exact replay](counting.py) · [Earlier reports](ROUTE.md)

## What the observer knows

Count intakes from the purchase on opening A after 18[57]. An intake is a maximal run of receipts at an observer. Its last receipt closes the intake. The next issue confirms the close. When making the forecast at 69 allow that confirming issue. The mark is the highest lifetime credit of 96 delivered to 69 so far, including reports through intermediaries.

Keep the [three matches, complete onward transfers and nine arrows](ROUTE.md#second-forecast-without-timing-the-forward-payments). Eligibility is checked afterwards. On F the prediction was suggested by inspecting the base and additions 40, 102, 164 and 211. Across the eligible purchases the seventeenth close is at credit 75 on 123 and at 76 on three. **F40 and F123** have identical signed records at 69 through the confirming issue at the sixteenth close and identical reports from 96 up to then. The next close comes at 76 on F40 and 75 on F123. Both read 67, 67 and 71 at credits 73, 74 and 75. The difference is the extra receipt at 76 on F40 before the next issue. By the eighteenth close the mark has increased by only zero or two more credits.

For a further test, give one extra unit to 75 on F base and on F0, 17, 23, 40, 63, 73, 102, 119, 137, 164, 176, 178, 209 and 211. Call this menu P. The report prediction and the two local counting rules below were specified before acquiring these records. P base repeats F75. Register 96 with 69 in both traversal orders. All signed records and registered reports agree between orders. P40, 63, 73, 102 and 211 lack the required comparisons. On all ten eligible trials the next close came at 75 and the mark advanced by four as predicted.

One can also identify this step retrospectively. Through 69[85] on these eligible F and P trials there is exactly one interval between consecutive closes containing at least two issues, at least two receipts and a gain of four on the registered mark. It ends at the seventeenth close. This is an observed relation between local records. We can test it without assuming a physical duration.

## Two rules for proposed intervals

Can local counts reproduce the [joint assignment of dates](ROUTE.md#second-forecast-without-timing-the-forward-payments)? Use those adjusted longest paths to check a candidate scale. Subtract the first close's date separately at each observer. The following rules read only local signs after the purchase.

* At 96 count two per step between closes. Double the first step made of exactly three issues and two receipts. Keep a bit for whether the bonus has already been used.
* At 69 count two per step between closes. Double the step **to close number 17**, counting the first close as one. This choice was made after inspecting F, including exceptions to the first rule.

The bit rule at 96 and the count at 69 agree **simultaneously with every assigned close** through 96[79] and 69[85] on all 390 eligible trials in the table. The totals include overlapping purchases. The check covers closes no later than the indicated lifetime credit, even if that credit itself leaves an intake open. On F base the first disagreement after these limits is 96[83] and 69[94] respectively.

## Agreement with the assignment and what the other delays force

Use the same sixteen books and retain the short waits, withholding every delay equation on 170 → 131, 131 → 96 and 96 → 69. The replay first checks the proposed assignment is strictly feasible against all signed dependencies and has unit delays on retained payments. It then tests linear implications over the rationals, allowing arbitrary positive delays within these conditions. The last two columns count where every interval from the first close through the cutoff is forced in proportion to the local reference interval. Use [59,62] at 69 and [53,58] at 96. A free difference can be varied slightly while preserving strict order.

| Menu | Eligible | Both local rules reproduce the assignment | All tested dates forced at 69 | All tested dates forced at 96 |
|---|---:|---:|---:|---:|
| [F](ROUTE.md) | 126 | 126 | 2 | 8 |
| [S](REPORTS.md#what-each-observer-has) | 128 | 128 | 2 | 5 |
| [D](REPORTS.md#what-each-observer-has) | 126 | 126 | 2 | 7 |
| P | 10 | 10 | 0 | 8 |

A shorter set of readings is often forced. Here each entry counts trials on which the indicated endpoints close intakes **and** the equations imply the full set in units of one fourth of the local reference interval. The local rules above recover every one of these forced sets.

| Intervals tested | Required durations | F | S | D | P |
|---|---|---:|---:|---:|---:|
| [Four at 69](FIFTY.md), 59–62, 62–84, 73–75, 82–84 | 4, 26, 4, 2 | 111 | 112 | 111 | 5 |
| [Second set at 69](INCREMENTS.md), 46–48, 84–85, 70–73, 82–84 | 2, 2, 2, 2 | 109 | 110 | 109 | 5 |
| [Three at 96](INCREMENTS.md), 42–43, 71–72, 64–67 | 2, 2, 4 | 113 | 117 | 114 | 0 |

In particular none of the ten eligible P trials has all the required closes for the last row. Agreement through 79 on those purchases does not test that triple.

## Why use different rules?

Initially we tried the bit rule at **both** observers. It misses at least one proposed date at 69 on fourteen eligible purchases of each of F, S and D and three of P. It also fails a stronger test on additions 164 and 209 in each of F, S and D. The retained equations force all four durations in the first row. The bit rule doubles a step ending at credit 61 and leaves 73–75 short. On the other hand, any fixed duration for the block of three issues and two receipts at 69 would miss at least one of the [two identical blocks](ROUTE.md#can-a-repeated-sequence-of-payments-time-these-intervals) on F base. Earlier history matters.

These formulas reconstruct **one feasible choice** on the specified domain. Both clocks count events driven by the same payments. Neither formula provides an independent measurement of the repeatable delays. The law's own lifetime credit counter still counts receipts. A test of elapsed time should resolve the duration of the two identical blocks at 69 using an independently calibrated signal.

Run `python3 -IBS counting.py` here. Run `python3 -B seventeen.py` with the native dependencies to repeat the P registrations in both orders and check the decompressed archive.
