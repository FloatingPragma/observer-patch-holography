# Can W tell whether C spent the original arrival?

**W can tell whether C spent a unit. It gives the same reading when C spends a real replacement.** On the repeated-A preparation, the replacement arrives at C with word 0 and reaches W with word 1. Spend that same replacement *before* C hears from V and W reads 0. The change follows what C had already received. [Native tickets](books.json.gz) · [Independent reader](read.py)

## Two real arrivals at C (1, 2a, 2b)

Start from the [six two-label preparations](../README.md#two-calibrations-on-the-same-marked-receiver) on the 29-resident Level 202 guide. V = 32674326 makes its three registered issues. On C = 32674321’s first credit, V’s third issue carries word 0 on direct funding, 3 on restored mixed intake, 1 on AA, 3 on AB and BA, and 2 on BB. Put that unit in local custody. Both inlet labels remain installed throughout.

An independent blank payer X = 33360904 starts vacant. Give it one resident and purchase three successive issues in its ordinary door order. Its first two payouts go into local custody at their destinations. On X’s **third issue**, its unmarked payment becomes C’s **second credit**. C now has its resident plus the replacement; the original remains in its tray.

Give C one issue opportunity. To spend the original, first retire the replacement into its own tray and restore the original. To spend the replacement, leave it at C. The third arm parks both. A fourth arm sends and spends the replacement before V’s third issue reaches C, then parks the original. The outside custody records identify which unit was available in each arm.

A separate vacant worker 32674377 receives a resident and one grant. Its first issue delivers a blank marker to W = 32674416, guaranteeing a **positive W credit in every arm**. W then attempts two issues. A local grant funds its second only if the opportunity would otherwise refuse. On AA the readings are:

| Work spent by C | C’s first and second credits | W’s first credit | Grants W needs for issue 2 |
|---|---|---|---:|
| Original restored | V (1), X (0) | C (1) | 0 |
| Real replacement | V (1), X (0) | C (1) | 0 |
| Neither | V (1), X (0) | Independent marker (0) | 1 |
| Replacement before V arrives | X (0), V (1) | C (0) | 0 |

W pays 32674423 on issue 1 and 32674377 on issue 2 in all four cases. Both issues repeat W’s first received word. On BB the late replacement gives word 2. On restored mixed, AB and BA it gives 3. The early replacement gives 0 on all six preparations. These comparisons use actual payer and receiver ordinals. One positive W receipt suffices to discriminate the parked arm. The grant price on issue 2 independently measures the missing purchasing power.

## Which future comparisons can distinguish the two deposits?

On each original/restored versus replacement pair, **every native array is byte-for-byte identical at C’s credit 2**, immediately before C’s opportunity. The acquisition checks the complete bank including earlier tickets, stocks, doors, labels, retained pages and clock fronts. There is also a direct proof. Through X’s arrival both arms perform identical admissions, payments and custody operations. On the original arm retiring the replacement and returning the original changes C’s stock by −1 then +1 with no intermediate service. On the replacement arm the stock stays at its already matched value. No other native field changes in either case. For any common future grants or commands chosen from these native records, the next record agrees and induction gives agreement on every subsequent step. The separately kept custody history tells the two interventions apart.

This test also checks the two standards with different predicted magnitudes in the [earlier current comparison](../README.md). On direct funding and restored mixed intake both types of spend save W one grant, and both send it the same two directions. Those responses cannot calibrate a magnitude difference of three versus zero. The provenance words distinguish the standards and remain fully available when the original is parked and X pays instead. No independently measured electric phase, signed amount or product-specific energy follows from that distinction.

Run `python3 -IBS read.py` to verify the positive tickets, ordinals, marker, price and source words. With NumPy and the native compiler, `python3 -IB acquire.py` repeats six source histories and four interventions under both incoming priorities and two collar widths, **96 native arms**, and checks the decompressed archive.
