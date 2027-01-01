# Does one earlier count at 5 predict the next return?

**2a and 2b · Before running the extra transfers.** Use bounded Level 202, q97 seed 1477, 18’s receipt 57. Register 5 and 46. On original B and moved A, 5 hears 12, 14 then 0 at three successive receipts, alternating with payments to the same partners. At both of the last two it knows receipt 187 from 46. One bit separates the cases. Did it already know 187 when it heard 12?

Predict at 5 immediately after hearing 0, at local receipt $k$. Require its six most recent entries to be −12,+12,−14,+14,−0,+0. Make the prediction at **every** such occurrence with both latest marks 187.

* Yes. Predict 5 will pay 12 and hear from 12 next, learning 190 from 46. Predict 46’s receipt 188 will already know $k$. This puts three receipts of 46 inside the window.
* No. Predict the same two entries with the mark still 187. Predict 46’s receipt 188 will already know $k+1$. This puts the window inside one interval at 46.

Check the mark prediction, the return count at 46 (exactly the predicted credit), the full forecast and each strict enclosure separately. Missing required entries are misses. Retain any cases with the same information at 5 but different outcomes. Score the comparison from just the last two marks as a control.

For both A and B and each of the unchanged and one-unit shifts from 46 to 14, transfer one additional unit from any of 25, 29, 31, 44, 50, 71 to any different member of that set. Test all 120 preparations with ordinary priority in both service traversals. Check distinct whole continuations and whether the pair of local histories repeats. A successful forecast concerns receipt order. Any inference about proper duration requires a separate calibration.
