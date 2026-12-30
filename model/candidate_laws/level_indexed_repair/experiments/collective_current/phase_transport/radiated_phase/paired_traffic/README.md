# A passing pulse changes who gets paid next

At 62737 the joint launch points the next payment toward 63112 after the crest. On the blank, the next payment goes to the flank observer 62832. After the trough, both point to 62832. Across the crest, trough and two intervening or following intakes, 62737 receives **two payments from each neighbour and sends two back to each** in either preparation. Observers 64157 and 62751 record the same pattern on their own contacts. [Original books](../wider.json.gz) · [Receipt reader](read.py)

The crest and trough occur on successive receipts from the named clock payer. Each clock intake is followed by another intake without that payer. The dates below count from the receiver's first clock payment. Delaying release by one source-clock payment advances each listed ordinal by one. On both window/schedule settings, either path alone gives the blank reading and swapping the two joint paths preserves the pulse reading.

| Receiver | Crest / trough ticks, early | Side 0 / flank (side 1) / clock (side 2) |
| --- | --- | --- |
| 64157 | 2 / 3 | 64158 / 64146 / 64132 |
| 62751 | 4 / 5 | 62744 / 62746 / 62748 |
| 62737 | 6 / 7 | 62742 / 62832 / 63112 |

| Four successive intakes | Incoming sides, sorted within each intake | Outgoing sides in paid order |
| --- | --- | --- |
| Blank or single source path | 12, 0, 12, 0 | 20, 1, 20, 1 |
| Joint source | 012, 1, 2, 0 | 201, 2, 0, 1 |

Each intake pays out as much as it receives. The first subsequent issue confirms the next door after each clock intake. Under the cyclic door rule, the first payment reaching the flank after the crest therefore takes **one** issue on blank and **three** on joint if service continues. After the trough it takes one in either case. At the end of the four intakes the receiver's paid-in and paid-out ordinals on every physical contact, its holding and its next door all agree.

**What the flank records (2a, 2b).** On 62832's sixth receipt from 62737, the blank books show a single payer and one payment back to 62737. On the joint launch, three payers appear in that intake and 62832 pays **62839, 62793, 62737** in that order. On the next receipt from 62737 both arms again give the single payer and the one return. On the delayed release the distinguishing ordinal is seven. Both outer payees confirm the predicted payments. All three flanks give this comparison on both settings and release dates. The 12 paired comparisons each include five source controls. [Registered outer payees](PLAN.md) · [Additional local books](payees.json.gz)

**Where that distinction ends.** Reading each of the six new exterior payees' complete books on its own gives exactly the same history for joint, swapped and either single launch. On the first window/schedule every exterior book also matches blank. On the other, 62741 and 62839 first differ from blank at local entries 854 and 842, respectively, for *all four* launches. The early three-payee coincidence is a reading of the flank and its partners' matching receipts. The individual exterior payees cannot identify the two-source pulse from their own books on these exposures.

This apparatus demonstrates a temporary, directional response during the passage of the pulse. Both door choices are ordinary mechanical settings of the prepared guide. The cost above counts cyclic issues, without a calibration of transverse distance, an independent charged test body or a measurement of its deflection. An electric-field interpretation still needs a probe whose response changes with independently measured charge at fixed pulse and guide preparation.

Run `python3 -IBS read.py` here. To repeat all 20 native exposures locally, run `python3 -B acquire.py`. Acquisition adds six observers to book retention only, checks all older books and source serials byte for byte, and compares the six new books with the saved archive. [Native acquisition](acquire.py)
