# Which outlets can report an opposite response on their own clocks?

**Two source settings out of 76 allow a nonzero equal-and-opposite reading.** Observer 34 can give one beep for a terminal payment at its own credit 65 or 67. Observer 37 can beep at its own credit 65 or 66. On the second settled sphere, each gate responds only when the extra grant was made at its own site. The two readings can vary independently. We selected these gates after examining both openings. They measure terminal timing and provide controls for charge and force experiments. [Observer stamps and algebraic ranks](readings.json)

We decoded the [308 native exposures](../record_scan.py) again. The same three ordinary grants are present in both backgrounds, with one moved from 0 to 1. For each donor separately, compare zero grants with one to identify its missing terminal ticket, then one with two to identify its added ticket. Read the clock on the original book in which the terminal issue occurs. Every issue has side 1 and paid word 249. A fixed meter assigns a real score to the issuer and its local stamp. We require the R-minus-L changes in the missing and added scores to sum to zero across all 76 comparisons. This specifies a reader of the unsigned tickets and one common meter across settings. [Original registration and inputs](../PLAN.md)

| Donor on seed 1879 | Missing in L | Missing in R | Added in L | Added in R | Gate's shifts, missing / added |
| --- | --- | --- | --- | --- | --- |
| 34 | 35 @ 65 | 34 @ 65 | 34 @ 67 | 35 @ 65 | +1 / −1 |
| 37 | 37 @ 66 | 34 @ 66 | 32 @ 65 | 37 @ 65 | −1 / +1 |

Each cell names the issuing station and **its own receipt count**. Observer 37 issues side 1, ordinal 24 at entry 136 in the first missing comparison and at entry 135 in the second added comparison. Its paid word and ordinal agree, while its local clock separates the two readings.

## What other calibrations can measure

A table with one freely chosen score for every observed combination of outlet, credit, entry and door ordinal has 27 independent inputs. The equal-response equations have rank 12. Their solutions can change the measured response in exactly two independent ways, both in the table above. The other 74 donors give zero for every solution. Looking up the outlet and local credit alone already realizes both exceptions. A separate affine meter at each outlet, with independent offset and linear coefficients for all three local counters, gives zero on all 76 when equal magnitudes are required. Arbitrary scores depending on outlet and ordinal alone also give zero.

To verify completeness, let each endpoint select one table entry or supply its affine features. Form one equation per donor by adding the missing and added score changes. The missing change is forced to zero exactly when its row lies in the span of those equations. Exact rational reduction tests this condition and counts the independent remaining responses. The two explicit gates attain the full dimension over the reals. [Reproducer](check.py)

**An unknown relative gain changes the affine conclusion.** Allow a finite positive gain depending on the donor and opening. A vanishing change on either side still forces the other to vanish. Propagating just those equalities through the local stamps forces the same 74 zero responses. For the affine meters it also forces the added shift to equal **minus twice** the missing shift at each exception. For instance, score only observer 37 by 67 minus its credit. Its shifts are −1 and +2 for donor 37, zero elsewhere. Scoring only 34 by twice its credit minus its entry plus three produces the same pair only for donor 34. An independent gain calibration would be required to interpret either ratio.

**Which zero is available to the detector?** Each collector can retain its own counters at the common opening. Allowing arbitrary lookup on the three changes from that opening again permits only donors 34 and 37. A different comparison subtracts the *closing* counters of a separate lower-dose run before scoring a ticket. With those additional records, donor 32 on seed 1879 also admits a nonzero response. Those subtractions compare two histories; they do not measure an elapsed interval on one clock during a flight. No row gain follows without an independent charge or static work measurement, a calibrated separation and the remaining requirements of OW-01 or OW-20.

Run `python3 -IBS check.py` here. The checker verifies the three input fingerprints, decodes all six original collector books in each exposure, computes the ranks, and checks both named gates and both affine examples on every donor.

Both gates missed the prediction for the third marginal ticket. A wider test used every donor’s complete local paid history across twelve loadings and separately tested what a collector can learn from incoming remote clock marks. [Held dose, full messages and controls](../dose_ladder/README.md)
