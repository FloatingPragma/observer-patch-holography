# What changed in the free flight, and what changed in the ruler?

After a source pulse, **55 of 192 probes took a first step ending closer to the source than their blank counterparts, and 39 ended farther away**, on all four independently purchased rulers. The bounded Level 202 screen accounts for 19 of the 55 closer cases and 13 of the 39 farther ones. The other first steps include 62 cases with the same recipient in both flights. In 36 cases the comparison depends on the purchase.

This is a follow-up to the [192 forecast free flights](../PLAN.md). Each launcher admitted one new grant after the source had cleared. Its complete ordered route matched the existing frozen forecast. Before reading those held books for this follow-up, we selected the measurement stations from just the forecasts and the blank flights. We then made 1,656 independent purchases on copies of the cleared openings. Two door seeds, four source positions, two source doses and four launchers were tested on complete Levels 2 and 3 and the bounded Level 202 opening. Bilateral payment counts agree on every working contact. All distinct pairs used below had positive squared work range. [Registered protocol](PLAN.md) · [Purchases and station names](bids.json.gz)

### Compare two first steps on the same ruler

Keep the source s and the launcher fixed. Let b be the first recipient of the blank probe and h that of the source-treated probe. Price s→b and s→h from separate purchases on **the same opening**, then compare them. A smaller range means that the new first payee lay closer than the original first payee. Either probe might itself have moved outward from launch. The columns give counts out of 192, in the order **closer / equal / farther**.

| Opening and purchase per buyer | First payee | Final working site |
|---|---:|---:|
| Blank, 24 grants | 68 / 71 / 53 | 99 / 19 / 74 |
| Source-treated, 24 grants | 70 / 70 / 52 | 74 / 29 / 89 |
| Blank, 96 grants | 80 / 62 / 50 | 37 / 9 / 146 |
| Source-treated, 96 grants | 74 / 64 / 54 | 36 / 2 / 154 |

All 192 terminal site identities changed. In five Level 3 comparisons the treated probe reached the external collector. In those five rows the final working site is its last payer; no distance is assigned to the collector. For the other 187, where both landings are observed at working stations, the final 96-grant comparisons are 32 / 9 / 146 and 31 / 2 / 154, respectively. Changing the purchase from 24 to 96 changed the terminal comparison's sign, including transitions through equality, on 88 blank and 83 treated rulings. The count is sensitivity to this finite work instrument, with no statistical sampling assumption.

### Price the same station twice

For a source s and site v, give each the same bid k on separate copies, leaving the other sites to perform ordinary repairs. Let N(i,j) count issues by i after j receives that bid. The squared work range is [N(s,s) + N(v,v) − N(s,v) − N(v,s)]/(3k). A no-purchase copy of each cleared opening makes zero additional payments. A new pulse changes these marginal work prices. With a 96-grant ruler bid, even the **unchanged launch station** became closer in 14 comparisons, stayed at the same price in 15 and became farther in 163. Moving the probe cannot explain that observation.

The reader evaluates both ways of decomposing a change of squared radial step. First compare both destinations using a blank ruler; then add the change of ruler at the new destination minus its change at the unchanged launcher. Alternatively use the treated ruler first and apply the same correction at the old destination. Both identities hold exactly at every launch and every last working site. [Independent check](read.py)

### Two launches on a bounded Level 202 screen

On seed 1477, pulse source 0 with 96 grants. Use the 96-grant **blank** work ruler on both paths. At launcher 1 the blank first recipient is station 4 and the new first recipient is 6. Their squared ranges are 13/9 and 49/36. The new payee's range is **0.9707 times** the old payee's. At launcher 2 the first recipient changes from 9 to 1. The squared ranges are 119/96 and 397/288. Here the ratio is **1.0545**. The treated ruler gives 0.9574 and 1.0504; the 24-grant rulings also preserve the two signs. These station numbers index this panel's roster; the archive gives their full Level 202 lane addresses.

The work comparison provides a common operational ruler for a specified preparation, a named source and the measured flight. It excludes the claim that this source pulse always redirects the first paid step inward on that ruler. It leaves proper distance, release from rest, elapsed flight time and the inverse-square acceleration with unfitted strength open. A change of settled source traffic can affect both the future route and the instrument used to describe it.

Run `python3 -IBS read.py` for all comparisons or `python3 -IBS read.py --case 202/1477 0/96/1` to inspect the exact prices at one launch. In the simulation environment, `python -IB acquire.py` repeats the ruler purchases from just the forecast and training archives. [Station selection](selection.py) · [Native acquisition](acquire.py)

[Five of these stations test the flat three-dimensional interpretation of their measured ruler.](SPATIAL.md)

[The price limit resolves all 192 first receivers without choosing a survey budget.](limit/README.md)

[Which of these same five buyers can date a round trip?](echoes/README.md)
