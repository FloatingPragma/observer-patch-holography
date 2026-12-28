# What happens to the two signed responses at the next loading?

**Both clock gates missed their first held forecast.** On the second settled sphere, moving one background grant from 0 to 1 had produced opposite shifts on the first and second marginal tickets for donors 34 and 37. We kept the six terminal stations, their clocks and the two gates fixed, then increased the donor loading. A response that transfers to the next dose should alternate sign. Both third-ticket shifts were zero. [Registered forecasts](PLAN.md) · [All gate readings](results.json)

| Donor, seed 1879 | First ticket shift | Second | Predicted third | Measured third | First dose with identical terminal stamps in both backgrounds |
| --- | ---: | ---: | ---: | ---: | --- |
| 34, gate at 34 on credit 65 or 67 | +1 | −1 | +1 | 0 | Dose 4, station 34, entry 143, credit 68, door 1 ordinal 25 |
| 37, gate at 37 on credit 65 or 66 | −1 | +1 | −1 | 0 | Dose 3, station 35, entry 133, credit 65, door 1 ordinal 23 |

At each dose n the station identifies the one terminal ticket added relative to dose n−1. It reads the issue in the higher-dose run. Write Δ(n) for the right-minus-left difference in its score under the two backgrounds. When withholding and adding a grant at dose n give opposite responses, Δ(n) vanishes precisely when Δ(n+1) vanishes. This implication holds with any positive finite gain. A single identical reading at any dose therefore forces a zero difference at every connected dose. In the first 120 fresh runs this eliminates the original two clock gates even if an analyst can choose a new value for every observed combination of outlet, entry, ordinal and credit. The 136 equations span 31 dimensions on 70 signatures, leaving zero observable differences. [Exact reader](analyze.py) · [Three donors’ native exposures](books.json.gz)

## What if each collector reads its entire paid journal?

We next froze the same test for all other donors. Across 1,828 distinct exposures, all twelve marginal tickets were identified for each donor on both backgrounds of each opening. The station could read its complete ordered journal of paid operations and carried source-label bits, its own local funding and the opening. All 76 donor/opening combinations had at least one dose where the left and right journal prefixes through the ticket were identical. There were 365 such pairs in total. Every score of these inputs that transfers the opposite response between adjacent loadings therefore gives zero throughout. The direct equalities suffice for individual positive gains at each comparison. An independent linear calculation with equal gains verifies zero response on all 836 comparisons. [Protocol](PREFIX_PLAN.md) · [All 76 certificates](prefix-results.json) · [Additional native exposures](remaining.json.gz)

This is a test of using a common physical interpretation of adding and withholding one grant across nearby loadings. The single-dose exceptions in the earlier experiment are genuine. Requiring transfer between doses is an additional laboratory hypothesis. A detector of force or electric charge could instead measure signed work or a trajectory on a calibrated field preparation. Neither the physical sign nor a Coulomb strength is selected by these local payment counts. [Original single-dose clock readings](../clock_readers/README.md)

## What changes when the collector reads another observer’s clock?

On ordinary payments, the issuer can also learn the latest credit its neighbours have heard from Ada and Bea. Two identical paid journals can carry different news from those clocks. On dose four at donor 34, for example, the terminal issue agrees at entry 143 and credit 68. An earlier payment from 23 carried Ada’s mark 132 on the left and 131 on the right, with Bea’s mark 128 on both.

We repeated native acquisition of the 1,824 marginal tickets to read all clock marks and pair pages received by the issuer up to the terminal payment. With the full paid journal, its own funding and incoming pages available, every fitted opposite shift is still zero. Including the received clock marks permits a nonzero equal-and-opposite shift in **52 of 76** donor/opening combinations under the same 836 comparisons. Their response space has dimension 37. Fourteen donors have a directly identical full local history at some dose, including the incoming marks and pages. The stronger compact-journal conclusion applies to the particular records the detector reads. [Native marginal records](marginal-messages.json.gz) · [Exact scores and constructive examples](message-scores.json) · [Paired full-history audit](local-messages.json.gz)

**The fitted clock score failed on a new dose.** We froze one table that gave +1, −1 in alternation for all twelve loadings at donor 34 and satisfied the equations for all other donors. We assigned zero to any unseen input. At dose 12 the old reading of −1 reproduced. At dose 13 the forecast was +1. Both runs issued (34, 1, 30) at entry 164, credit 74, with previously unseen local inputs. The frozen meter returned zero. This separates the ability to read a change in remote clock reports from a transferable electric calibration. [Forecast](HELD_GATE.md) · [Held measurements](held-gate.json)

## Reproduce

From this directory, use the law’s Python environment to rerun the actual settlement and compare the books. The algebraic analyses can use standard Python.

```sh
python3 -IB acquire.py
python3 -IB acquire.py --remaining-donors
python3 -IBS analyze.py
python3 -IBS prefixes.py
python3 -IB local_messages.py
python3 -IB message_scores.py acquire
python3 -IB message_scores.py read
python3 -IB held_gate.py
```
