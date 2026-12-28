# Three return witnesses, one price at a common receiver

A single unmarked release from **32674326** can finish at any of three stations. After each return, an identical recovery operation delivers one unit to the same empty meter, 32674353. One more grant there completes a task at **32674358**, on that observer’s first receipt. The no-flight, bypass and collector controls require two grants at the meter. The charge assay preserves the launcher's **+1 increment relative to its matched blank** on every setting. [Registered forecast](../PLAN.md#one-price-after-three-different-captures) · [Complete paid records](books.json.gz) · [Scored readings](readings.json)

Use the original held launcher's two settings, the two primings of 32670748 and both receipt priorities. On every run the paid setup and the complete scientific flight through clearance agree word for word with the [original held archive](../held.json.gz). There is no further funding in flight. Each recovery starts only after clearance. Give one fixed grant to each of A = 32670746, B = 32674400 and C = 32674310. A vacant terminal keeps its grant. An occupied terminal now has a spendable excess. The three grants and payments at the common meter are supplied operations. “Price” counts **only the subsequent grants at the common meter** before the witness receives its first payment. It is an operational price in native units.

| Scientific capture | Working payments from that capture to the meter | Subsequent grants at the meter | Witness tasks |
|---|---:|---:|---:|
| A | 13 | 1 | 1 |
| B | 1 | 1 | 1 |
| C, with the prior payment from 32670748 | 25 via A | 1 | 1 |
| C, with direct setup funding at 32670725 | 21 via B | 1 | 1 |
| No capture at A, B or C | 0 | 2 | 1 |

The result covers all 24 returns and 16 other scientific flights on the intact fixture. At C the recovered unit reaches 32670725 after nine payments. In these runs that station next pays 32670748. Its earlier payment history determines which route the unit can subsequently use. Under the long-branch control, leave working station 32670741 vacant on the A lead. The same flight still fills C, and after 13 recovery payments the unit fills this new vacancy. The meter then costs two on all six matching scientific arms. **Changing the recovery lead changes the observed price at fixed source increment.** All 85 assay stations remain parked during this control.

**Independent standards.** On the 40 intact preparations, a direct deposit at either A or B gives price one. Two direct deposits, one at each, give price zero because the two recovered payments already caused the meter to pay the witness. A fresh deposit at C follows a different route from C after a scientific flight. It enters the *outward* guide after nine payments to 32670725. Across the 24 return settings the price is still one. In the eight collector settings it reaches collector 33358365, and in the eight bypass settings it stops at 33363990. Those 16 fresh C standards cost two. With the cut, direct A costs two, direct B costs one, and direct A+B costs one. Every price is closed by a positive first receipt at 32674358. The checker also verifies that earlier retained meter grants produced no task.

**The absolute assay offset moved.** This part of the original forecast failed. The 85 original hand tables give raw residue 2 on every new blank and 0 on every scientific shot. Subtracting the new matched blank modulo three gives +1 on every scientific shot, including the six cut controls, and zero on all direct standards. The earlier apparatus gave raw blank 0. The new leads redirect the initial hands of seven assay stations that had made no payment during the held setup and scientific paths. Reading their *first actual paid doors* in the complete old and new blank sequences gives changes of **1, 2, 1, 2, 2, 0, 0** in ascending physical station order, totaling 2 modulo three. The original 85 offsets and the fixed reference donor are used throughout. All scientific, recovery and charge comparisons concern one designed source and one apparatus. They supply neither a physical conversion to joules nor the source's electric charge or rest mass.

## Changing the task or its date

[Three-door tests](doors/README.md) give the same one-grant saving on each of the three next-service tasks. A returning payment changes the amount of external funding needed during serial extraction. Adding the meter's receipts up to the issue recovers the independent batch threshold in [270 of 270 comparisons](doors/CLOCK.md).

## Reproduce

From this directory run `python3 -I -S -B read.py` to verify both ends of every working contact, the published held words, every task and route, and the remeasured opening offset. Run `python3 -I -B price.py` with Python 3.11 or later, NumPy and a C11 compiler to regenerate the 46 preparations with six exposures each and compare the two physical collars of widths five and eight. Working recipients are checked against the physical Level 202 chart. The acquisition rejects any debit to an omitted working station. [Native acquisition](price.py) · [Independent reader](read.py)
