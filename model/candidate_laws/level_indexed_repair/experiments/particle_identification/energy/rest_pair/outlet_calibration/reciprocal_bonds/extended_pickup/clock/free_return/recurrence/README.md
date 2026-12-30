# When does one freely released payment make a recurring clock mark?

On a complete settled Level 1 sphere, observer 37 paid observer 100 at receipt counts **513, 516, 519 and 522**. Observer 100 saw all four calls and signed a reply to each. Observer 37 received the replies on ticks **514, 517, 520 and 523**. The lab admitted one grant at 37. No doors were adjusted and nobody intervened after release. Both observers use their own cumulative payment receipts as ticks. [Forecast](https://github.com/FloatingPragma/observer-patch-holography/commit/e1cdc633c9ee5d5cdf4a9ab1a968ef48b9ffaee3) · [Complete-sphere receipts](spheres.json.gz) · [Collider replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=free-clock-recurrence)

## How often does the mark return?

We settled the standard four-grant opening, seed 1477 and placement one, on each complete sphere. Every working observer in turn received a grant on a separate copy. We counted each of its working neighbours, including those that gave zero replies. A call closes when the neighbour pays back after receiving that call, and the initiating observer receives the reply before issuing a new call to that neighbour. Both books must match. This pairing permits intervening payments to other observers.

| Sphere and grant at the caller | No completed exchange | One | Two | Three | Four |
| --- | ---: | ---: | ---: | ---: | ---: |
| Level 0, one | 0 | 58 | 48 | 2 | 0 |
| Level 0, two | 0 | 36 | 55 | 17 | 0 |
| Level 1, one | 32 | 166 | 212 | 56 | 2 |
| Level 1, two | 0 | 57 | 213 | 179 | 19 |

With one grant, 320 of 576 directed caller–neighbour pairs completed at least two exchanges. The two four-exchange cases are opposite directions on the same bond, on separate releases. All 578 intervals between successive calls to the same neighbour measured three caller receipts, including calls whose reply never arrived. A finite counting argument fixes that interval wherever a sole surplus travels among single residents. The caller uses each of its three doors once per rotation. After a payment it must receive the surplus again before using the next door. Three receipts therefore separate calls through the same door. This argument gives no guarantee that the surplus returns. Every recorded flight ended at the drain.

Doubling the admitted work made the call interval vary. Of 1,118 intervals, 224 spanned two receipts, 890 spanned three, and four spanned four. On the same 37–100 bond, the successful calls started at 513, 515, 518 and 521. Their four answers still arrived at 514, 517, 520 and 523. One more call was unanswered. Two grants may move simultaneously, so each matched pair certifies an exchange between observers without identifying a particular unit on the return leg.

The variation has an exact local explanation. Let S₁ and S₂ be the caller's retained balances immediately before two successive calls through the same door. Between these cuts the caller has sent exactly three payments. Its receipt count therefore advances by **3 + S₂ − S₁**. With two surplus units, the balance before a payment can only be two or three. The resulting interval ranges from two to four receipts, and the records realize both bounds. Each observer can reconstruct its balance from its opening, admitted grant and own signed entries. This identity accounts for changes in the payment clock without assuming a uniform rate in proper time.

## Returning twice on the weighed B opening

For the [archived moving capture at B](../../../README.md), the release starts with nineteen occupied homes and one movable surplus at N (32674335). K is 32674328. Between two issues to K, N must pay both its other neighbours, including the originally vacant Z (32674332). Likewise K must pay its originally vacant neighbour F (32674307) between its two replies. An isolated surplus stops on paying a vacancy. Thus keeping a resident at **each of Z and F is necessary** for two completed exchanges on this opening, whatever the prepared door directions. This establishes a minimum for this specified bond and original occupied set.

Two additional residents also suffice with a measured door preparation. We aimed K at N and each side observer at its adjacent caller through nine paid issues. Every setup delivery was parked. Spare-copy purchases verified the opening doors. After release, the ordinary scheduler ran the entire Level 202 collar to quiescence. The first twelve transfers followed the prepublished route N → K → N → B → N → Z → N → K → F → K → G → K → N, with G = 32674317. Both parties made their two peer payments on local receipt counts 1 and 4. The flight stopped at 32676882 after 17 transfers. [Complete collar books, paid preparations and controls](books.json.gz)

| Preparation around the genuine capture | Free transfers to quiescence | Completed N–K exchanges |
| --- | ---: | ---: |
| Two residents and aligned doors | 17 | 2 |
| F alone, aligned doors | 5 | 1 |
| Z alone, aligned doors | 8 | 1 |
| Neither resident, aligned doors | 5 | 1 |
| Both residents, K aligned, side doors as found | 7 | 1 |
| Withheld movable grant, aligned | 0 | 0 |
| Blank source, aligned | 0 | 0 |
| Fresh B replacing the captured flight, aligned | 17 | 2 |

All eight combinations of collar width, service direction and intake priority gave these comparisons. The fresh B source reproduced every post-release signed record of the genuine capture. The apparatus detects reusable work from B and cannot distinguish its origin. The control with as-found side doors tests their joint setting.

**OW-03 remains Conditional.** Two observers can time several unsteered exchanges in their own receipts. The single-surplus interval follows from the three local doors and single occupancy. These data give neither an independently calibrated proper duration nor an oscillation selected by the rest energy of an identified body. A test of that premise needs two preparations with independently measured rest work, a common independent time reference and a blind prediction of their frequency ratio. The second grant in the complete-sphere test is a supplied dose. A distance or gravity scale remains open.

**Reproduce.** In this directory run `python3 -IBS read.py` to reconstruct the eight collar panels and both complete spheres using the saved notebooks. With the model dependencies installed, `python3 -IB acquire.py` and `python3 -IB spheres.py` repeat the native acquisitions and compare the archive contents after decoding. The collar reader matches the signed purchases, both clocks and the entire unique free route to its terminal holdings. The whole-sphere reader pairs each working issue with its recipient, includes drain payments in the work balance and checks both donor doses at every working site.
