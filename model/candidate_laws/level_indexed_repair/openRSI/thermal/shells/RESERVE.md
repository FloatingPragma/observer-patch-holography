# Can nine delayed units move a reading earlier?

**2a and 2b · OW-26 and OW-27 calibration · bounded opening 1486.** Yes on the first pair. Both endpoints distinguish the purchases at receipt 93 instead of 96. **The transfer forecast missed at 40.** On the second pair, 19 succeeds at 124 but 40 first distinguishes the purchases at 126, just as in the control.

[Forecast](RESERVE_PLAN.md) · [Native records](reserve.json.gz) · [Collection](acquire_fronts.py) · [Replay](reserve.py)

Use the [first clearance](FIRST_TIDE.md) on command zero. Give X units to 3 and $1040-X$ to 10. Hold back part of 3's grant until the first service boundary after its payment number k to 8. Both priorities give the same results. The acquisition compared both worker traversals before saving one copy.

## Payment 220 and receipt 93

Mark pairs are **absolute** opposite counts read at 19 and 40 respectively. The opening counts at 19 and 40 are 121 and 122. The last columns give receipt numbers where the purchases first differ, using either the [entire signed past](../PAST_93.md) or just local marks.

| Held at 3 | Marks at 312 | Marks at 728 | First differing past at both | First local difference at 19, 40 |
|---:|---|---|---:|---|
| 0 | 213, 213 | 213, 213 | 94 | 96, 96 |
| 8 | 213, 210 | 213, 213 | 92 | 94, 93 |
| 9 | 216, 210 | 213, 213 | 91 | 93, 93 |

At 312 with nine held, 19[93] already carries 40's mark $216-122=94$. At 728 it carries mark 91. Thus 40[93] precedes 19[93] only at 312. All forecasts on this pair held.

## Payment 290 and receipt 124

With nine held, the signed pasts first differ at 123 at both ends. At receipt 124 the two readings are **246, 243** at 416 and **243, 243** at 624. Observer 40 first sees 243 versus 246 at receipt 126. In fact delaying the nine at 416 changes 40's own record relative to its undelayed run only at 127. Restoring at payment 220 leaves both complete records unchanged, as forecast.

**What caused the change?** The initial withholding can affect the target readings. The later restoration at payment 220 for the first pair or 290 for the second follows both target receipts in the payment order. The replay locates those payments at issues 659 and 869 of 3 and checks their pasts across all eight books. On the second pair the past of the early trigger at 220 extends through receipts 98 and 100 respectively.

At fixed X the endpoint signed books and all eight book lengths stay fixed. At 728 and 624 even the complete books and marks stay fixed. Zero reserve reproduces every [original first lap](fronts.json.gz). The test changes when the purchase becomes distinguishable. It supplies no elapsed time or [tidal measurement](SWEEP.md).

Run `python3 -IBS reserve.py` here. The replay checks every saved cut and payment against the service recurrence, then reconstructs the marks since clearance from signed order. It prints the retained miss. To compare the native runs with the saved archive, run `python -B acquire_fronts.py --reserve` in the project environment.
