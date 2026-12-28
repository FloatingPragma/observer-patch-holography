# Do added and withheld grants move the outlet reading by equal amounts?

**On seed 1901 they shift the reading in opposite directions but by different amounts.** Moving one background grant from station 0 to station 1 changes the missing outlet from 36 to 32. If an additional grant responds equally and oppositely on the fixed detector, its outlet should move from 32 to 36. It moves from **32 to 33**. Observers counted every outlet, including those with zero payments. [Prediction registered before acquisition](PLAN.md) · [All 72 local books](books.json.gz) · [Decoded tickets](readings.json)

Use fresh copies of the same cleared whole Level 0 opening after its preparatory grants and sixteen probes. Background L funds 0, 0 and 1. R funds 0, 1 and 1. Each also funds station 8 with zero, one or two units, in the same simultaneous batch. All subsequent payments occur by ordinary service through clearance. The one-unit grant at 8 defines the common reference in each background.

| Opening and background | Missing ticket when 8’s grant is withheld, read in the one-grant arm | Additional ticket when 8’s grant is doubled, read in the two-grant arm |
| --- | --- | --- |
| 1901 L | 36, credit 67, entry 137 | 32, credit 67, entry 137 |
| 1901 R | 32, credit 67, entry 137 | 33, credit 68, entry 139 |
| 1879 L | 35, credit 65, entry 133 | 32, credit 65, entry 133 |
| 1879 R | 35, credit 65, entry 133 | 34, credit 66, entry 135 |

Each date is the issuing station’s own. Every listed payment goes through door 1; its ordinal is 24 on seed 1901 and 23 on seed 1879. The reader matches the issuer, door and ordinal across forks, checks that removing one grant removes exactly one terminal ticket and that adding one adds exactly one. It checks the complete three-, four- and five-ticket terminal sets before scoring.

The registered score is +1 for outlet 32, −1 for 36 and zero elsewhere. It applies to the *location* in both comparisons. The 1901 R-minus-L changes are **+2** when withholding and **−1** when adding. An independent opening, 1879, gives **0** and **−1** with the settings held fixed. Thus the proposed equal-and-opposite response fails on the selected preparation, while the unit difference in total collections holds in every arm. The setup establishes which observer paid and how its reading changes. An electric charge, a calibrated physical field and a force on the same moving species would require further measurements.

The all-donor follow-up tests every fixed scalar recalibration of these six outlets on the same two openings. Five actual comparisons force all scores equal even with a separate positive gain per donor. [Calibration theorem and held predictions](calibration/README.md)

On a separate Level 202 apparatus the same free unit passed two independently adjustable junctions before paying one of two work witnesses. The 85-station meter distinguished three source values after the flight. Each value allowed the same two turns and the same paid work at fixed settings. A marked flight and a reversed junction each gave their own positive detector control. [Two turns and a work measurement](two_turns/README.md)

[Replay the observer comparisons](https://ldc.floatingpragma.ai/?view=openwave&experiment=signed-source). Verify the cards against the actual books with `python3 -IBS cards.py`.

Run `python3 -IBS check.py` to read the archived local books with standard Python. Run `python3 -B record.py` to reacquire all twelve native exposures with the candidate dependencies. The latter also verifies all eight previously exposed zero- and one-grant windows against their complete original station books.

Observers 33358346 and 33358363 measured the locally spendable grant across one matched transfer. Its price after clearance depends on which neighbour can return a payment. [Moving work price](two_turns/recovery/moving_price/README.md)

At the positive probe the first marked reply arrives at the same local receipt count on both guides, even though their work prices differ. [OW-20 echo and work](../../particle_identification/matter/signed/repeated_incidence/matched_probe/range_reading/README.md)

At a fixed launch station a two-input sign reversal can leave the paid echo, downstream capture and work task identical. [Work at fixed probe and range reading](../../particle_identification/matter/signed/repeated_incidence/matched_probe/range_reading/fixed_probe/README.md)
