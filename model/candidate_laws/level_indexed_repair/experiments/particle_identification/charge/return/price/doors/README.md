# Does the recovered work depend on the door or the wait?

**One recovered deposit saves one grant at every door on the meter's next service.** The three amounts are different because the meter pays its doors in order. A later grant can have a different price if the earlier payments have had time to come back. In a timing control the same payee dates the recovery and the extraction on its own book. Its task costs two grants after either one or three credits. [Registered comparison](PLAN.md) · [560 assay forks](books.json.gz) · [Prices and clock readings](readings.json)

## Three directly witnessed tasks

The scientific source is 32674326. Keep its earlier preparation and scientific flight through clearance. As on the [common-price apparatus](../README.md), give one recovery grant to each of A, B and C. For the tested intact returns this delivers one unit to the empty meter M = 32674353. The three challenges ask for a **new direct payment from M** to a named neighbor. The historical task is M→32674358, the first of the following three. The last two recipients can already have receipts from the preparation or recovery. Each identifies M as the payer of the new task. Price counts only subsequent grants at M.

| Recovered bank | Grant schedule | 32674358, side 1 | 32674400 (B), side 2 | 32676936, side 0 |
| --- | --- | ---: | ---: | ---: |
| A or B return, including C recovered through either lead | Together, next service | 1 | 2 | 3 |
| Matched blank, collector flight or cut recovery | Together, next service | 2 | 3 | 4 |
| A return, or C recovered through A | Separately to clearance | 1 | 2 | **2** |
| B return, or C recovered through B | Separately to clearance | 1 | 2 | **3** |
| Matched blank, collector flight or cut recovery | Separately to clearance | 2 | 3 | 3 |

For the first group of challenges we fork the same bank at doses 0–4 and stop immediately after M's next eligible service. There is insufficient time for one of its payees to send back a new payment. If M has holding \(s\in\{0,1\}\) and the target is \(j\) doors beyond its current ready door (\(j=0,1,2\)), the minimum dose is \(j+2-s\). This follows directly from the resident floor of one and the cyclic issue rule. The proof applies to any silent wait preserving the holding and the ready door. Two direct deposits at A and B illustrate the distinction between old and new tasks. Recovery has already paid 32674358 once at price zero. A *new* payment to that same neighbor now costs three in the first-service assay because the ready door has advanced.

For the second group, give one grant at a time and wait for complete clearance before admitting the next. On the scientific A return, the second grant sends M→B. B still aims at M. Its paid return immediately funds M's third door without a third grant. After the scientific B return, B had already paid M during recovery. The same second grant makes B pay 32674407, and no payment returns to M before clearance. A third grant is then needed. These readings are from the same launcher and the same one-unit deposit at the meter. Direct B funding on the A-prepared apparatus also shows that the scientific B route and a substitute grant can have different later effects. The receiver books and their matched issues decide the schedule-specific prices. [Independent direct-ticket reader](score.py)

## Who measures the wait?

**Both endpoints on B's own clock.** In the B-return preparation, B receives from 32674313 and pays the recovery ticket B→M at its credit 1. The control gives one grant at 32674407, whose prepared door now faces B. It pays B twice during the resulting circulation. Those payments advance B's clock by two. All 122 timing contacts were matched. None reach M, and its received deposit stays available. With the timer disabled, the new M→B task is recorded at B credit **2**. With the timer enabled, it is recorded at B credit **4**. In both runs one grant fails and the two-grant batch succeeds. The incoming and outgoing tickets give a measured interval of **one versus three B credits** at the same two-grant price. The timing intervention also changes B's hand and other nearby records. These two intervals establish no general independence from an arbitrary interacting delay or a conversion to proper seconds.

**A clock isolated from extraction.** In the main comparisons, separate paid pulses from 33358337 and 32670727 advance clock 32670720 after the original recovery. At its second credit that clock pays 32676865, who confirms the tick. Admit the meter challenge at clock credit 0, 1 or 2 under an external funding schedule. The task and wait use disjoint paid contacts. On all 30 recovered banks every extraction book, including the full serial continuations, stays identical at all three cuts. The waiting observer's credits come from paid receipts. The mounting supplies their timing relation to the external challenge. In the B-endpoint test above the same observer also directly witnessed both endpoints.

The detector certifies transferable work remaining after the three supplied recovery grants, as well as where earlier use changed later prices. It does not follow a named microscopic unit through the shared balances. We tested 30 banks from A, B, C, blanks, intercepted and cut flights, and direct-deposit controls at both payer priorities. The archived setup, science and recovery stages were matched word for word before every new assay. The 450 first-service and 90 serial assays were supplemented by 20 first-service assays on B's clock. Two physical collars of widths five and eight on the prepared complete Level 202 geometry gave identical books. All positive direct tasks have bilateral receipts. The scorer keeps the lower failed doses even when they were silent.

The meter's own receipt count also dates the payments that return during serial extraction. [Serial prices and M's receipt clock](CLOCK.md)

Run `python3 -I -B native.py` to regenerate the banks and compare the two collars. Run `python3 -I -S -B score.py` for the standard-library check using the archived preparations. [Native acquisition](native.py) · [Earlier recovery archive](../books.json.gz)
