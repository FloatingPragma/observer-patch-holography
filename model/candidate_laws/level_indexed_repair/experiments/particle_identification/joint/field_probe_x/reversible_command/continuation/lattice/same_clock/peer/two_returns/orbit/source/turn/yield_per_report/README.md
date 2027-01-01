# Does the work delivered per report track its frequency?

**2a and 2b · A test of one energy calibration.** H counts new reports from two branches. On separate copies P and D measure how many fresh grants their receipts save on an actual purchase. With ordinary traffic the fast branch produces twice as many reports and funds twice as many jobs per report. Eight interventions change the frequency ratio to **25/13** while the yield ratio remains **2**. This rules out one constant converting gross output per report to average report frequency across these driven trials.

[Prior releases](../README.md) · [Predictions for the additional purchases](PLAN.md) · [New passive bills](passive.json.gz) · [Replay](read.py)

## Same P expenditure on both releases

Use the two placements at P 662994 and P 1728332 with all eight openings at each. Each starts with 321 units apiece at P, H and D and one at each branch station. The [preparation grants](../PLAN.md) end at 16. **Reset all differences at the first purchase cut.** P counts H receipts. In the active run P pays a full extra triple after each of 32, 44, …, 116 using its own funds, beginning immediately after the price reading at 32. These cost 24 units in total.

| Reading | Passive, 24 to 128 | Active, 32 to 128 |
|---|---:|---:|
| Ordinary triples at P, D and H | 104 each | 96 each |
| Extra triples at P | 0 | 8 |
| Gross payments by P | 312 | 312 |
| P receipts counted by H | 104 | 104 |
| New X and Y reports at H | 13, 26 | 13, 25 |
| Gross grants saved by slow and fast deposits | 39, 156 | 39, 150 |
| Fresh grants added to P's bill | 91 | 102 |
| Fresh grants added to D's bill | 102 | 91 or 90 |

Every pair gives these counts. H counts contacts 25–128 or 33–136, including the extra P payments. H registers X and Y on separate copies with matching payment words. Every new reported leaf number advances by three. No report count or branch label at P enters the price estimate. H's count is an observer clock. The two spans need not take equal elapsed time.

## What the buyers actually pay

Freeze the other stations on disposable copies and buy 360 payments apiece at P and D, adding a fresh grant only for a shortfall. The purchases restore each buyer's door and leave one unit there. They never feed the continuing trial. Use increases in fresh funding Bₚ and Bᴅ. Call the numbers of ordinary and total P triples n and m. H pays P n times. D's two exterior doors supply E, calibrated on the [earlier free release](../../../../books.json.gz) and checked against every new book. E is 132 on both longer passive spans, 122 and 123 on the respective active spans.

The deposits at D from F are J = 3n − E − Bᴅ. Over complete turns F pays P equally often. Thus the slow deposits are S = 3m − n − Bₚ − J. Counting all buyer deposits gives **S and 2J**. Using P alone would give S and J, with equal yields per report even before intervention. The choice of receiving stations matters.

For example, on the first active placement J = 288 − 122 − 91 = 75. The slow deposits are 312 − 96 − 102 − 75 = 39. The [reader](read.py) checks each prediction against actual arrivals. Ending at 127 instead of 128 and ignoring F's partial turn misassigns one deposit on eight of sixteen active releases.

## The calibration under test

For a branch with W gross saved grants and N reports in one common span, propose energy proportional to W/N and frequency proportional to N. A common conversion requires

$$\frac{W_F}{W_S}=\left(\frac{N_Y}{N_X}\right)^2.$$

The passive ratio on either side is 4. On the active span the left divided by the right is **26/25**. This uses one common interval for both frequencies within each release. Rescaling its duration cannot remove the discrepancy. Keeping the same eight extra triples but starting at 24 instead gives **28/27**.

The reason is a branch balance. On these cuts each report corresponds in aggregate to nine payments by the middle and three by its leaf. The middle receives eight exterior inputs and one return from the leaf. Each leaf loses two payments to the collector. S also loses three there. Thus per report the input, usable output and loss are (8,3,5) for slow and (8,6,2) for fast. Both branch doors and pending balances repeat. The replay checks the complete turns and pending leaf receipts. The drive supplies m slow and m + n fast inputs. Thus both the report counts and the work change coherently with the drive, while the number of receiving buyers fixes the yield ratio.

**Pooled check.** For each fast opening take two copies, one with the slow grant at S, one with it at X. Use passive 24–128 on the first and passive 32–128 on the second, then compare two active 32–128 spans. P and D together pay 1,200 times on each side. The report totals are (25,50) and (26,50). This compares aggregate budgets across separate histories. The split of spending between P and D, H's spending and the external income need not match.

Giving different fixed prices to the two buyers cannot restore the conversion. With one saved P grant worth p and one saved D grant worth d, the yield ratio is always (p + d)/p. No fixed pair gives both 2 and 25/13. The comparison above counts each saved grant once.

These outputs measure jobs funded at a particular boundary. The intervention changes the drive. This test leaves open the energy of free matter, a relation at each natural period, and any identification of these payment patterns with particle excitations.

## Replay

Run `python3 -IBS read.py` here. The [additional acquisition](acquire.py) measures 48 paired bills at passive stops 24, 32 and 128. Both frontier orders reproduce the original passive payment books through settlement and the X and H registration. Run `python3 -IBu acquire.py` in the [native environment](../../../../README.md#replay) to compare again.
