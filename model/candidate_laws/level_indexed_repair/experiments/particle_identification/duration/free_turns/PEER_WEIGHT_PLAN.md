# Can observer 12 time a source that pays for work?

Use level-indexed repair v0.1 on the bounded Level 202 q97 account, seed 1477. Reproduce the [original single purchase](source_race.py) on the settled bank after funding 5 and 12. Keep that flight as a reference. Pay for all changes of first exits before release, parking each delivery. Admit exactly one grant at 27. Make no other purchase on the measured flight.

## 1 · Single source and work

Expect the original 27, 12, 5, 0, 7. Between 7 and its return to 0 insert

    16, 33, 52, 79, [loop], 52, 35, 52, 33, 16, 7, 18, 7.

At 79 expect the following loops in order of setting.

| Setting | Between reaching 79 and paying 52 |
|---|---|
| 7 | Empty |
| 8 | 110, 79 |
| 9 | 110, 83, 110, 79 |
| 10 | 110, 147, 110, 83, 110, 79 |
| Control | 108, 79, 110, 79 |

After 7 pays 0 expect the old suffix through 3, 10, 3, 0, 5, 12 and 25 to 207. Test both service orders. At both receipts at 12 and the first two at 52 price three consecutive issues on matched copies. Predict two fresh grants if retained and three after parking one payment. At the endpoint expect three and four. Parking should remove every subsequent issue on a separate copy. Buying one replacement should restore the full suffix and price at every cut. Retain any failure. A successful replacement would leave the identity of individual units open.

## 2a · What the detector sees

Read only the payment books since release. Predict the same opening at 12 in every case. The first receipt is from 27, then 12 pays 5, then 5 pays 12. Ask the [previously calibrated listeners](PEER_SEPARATE.md) for the setting without showing them the launch. The control at the transfer count of setting 9 should give 79 a new payer before its first payment to 52.

## 2b · Timing prediction

Keep the [previous delay rule](PEER_STEPS.md), including the full ordered local histories since release. For the four settings predict that the change at 12 from setting 7 equals the change between the first two receipts at 52, term by term. Predict increments of 0, g, 2g and 3g using only the earlier 64 calibration releases. The control should leave the change open despite matching the count. Test also whether a common shift at the second receipt at 12 can change the baseline without affecting any prediction. These intervals include handling. The final law, proper time and rest mass remain open.
