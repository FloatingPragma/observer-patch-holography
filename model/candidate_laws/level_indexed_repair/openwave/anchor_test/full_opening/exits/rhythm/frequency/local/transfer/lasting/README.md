# One grant, 119 matched pulses and the end of the rhythm

**2a and 2b · OW-03/30.** On blank a single grant at 11 changes both deliveries in the [short trial](../DURING.md). The change lasts for many turns. **Observer 26 can put both the mark at 11 and its arrival at 18 inside one gap between successive payments to 17.** The gap advances by three of those payments per pulse. At the next pulse even that dating becomes ambiguous.

[Full signed books](books.json.gz) · [Check](read.py) · [Reacquire](acquire.py)

## The comparison

Use the complete Level 0 opening 1744, placement 1, stock four. Neither A nor B is supplied. From launch give 864 units to 1, 864 to 0 on its second receipt and two to 32 on its 54th. Supply **one** unit to 11 on the intake following issue 302, 308, 310 or 317 of 11. On a control copy wait until the entire release clears to give 11 that unit. After this last clearance every signed contact has the same total in all five experiments for each priority. Every grant date is local. Compare the same numbered payments on the two books at their ends.

Start at turn $j=0$. Count the issues at 13 before receipt $81+4j$ from 14, then subtract $12j$ for display. At 0 count issues between receipts $104+5j$ and $105+5j$ from 11. The following pairs give the displayed count and the gap. These are all 124 common comparisons through clearance.

| Give 11 its unit | Turn 0 | Turns 1–120 | Turn 121 | Turn 122 | Turn 123 |
|---|---|---|---|---|---|
| After clearance | 246, 6 | 246, 6 | 245, 6 | 242, 3 | 242, 4 |
| After 302 | 244, 3 | 244, 3 | 244, 3 | 242, 5 | 242, 3 |
| After 308 or 310 | 246, 3 | 244, 3 | 244, 3 | 242, 5 | 242, 3 |
| After 317 | 246, 6 | 244, 3 | 244, 3 | 242, 5 | 242, 3 |

One purchase after 302 therefore buys both advances for **121 consecutive turns**. On turn 121 the first advance narrows to one issue, then vanishes. The second reverses for a turn. Counting every early delivery as a separate unit of work would count the same purchase repeatedly.

## An independent date for the same signal

Use the [two pulse detectors](../../../README.md). On direct payments from 11, observer 18 marks an increase of five in the reported credits of 11 or increases of four then three. On the control there are no pulses after issue 240 through the end of the main discharge. On the four early purchases the first dates after 240 are respectively (247, 260), (247, 259), (259) and (259). On the 308 purchase the mark seen at 247 has no matching sender mark in the tested window.

All four early purchases then give the following rule for $i=0$ through $118$.

| Observer's comparison | Reading |
|---|---:|
| Posting of the sender mark at 11 | $685+30i$ |
| Number of the matched 11 → 18 payment | $114+5i$ |
| Issues at 18 when it arrives | $272+12i$ |
| Payments 14 → 13 before the mark | $90+4i$ |
| Payments 26 → 17 before the mark **and** before arrival | $68+3i$ |

To see why, match issue to receipt on each contact. Trace backwards through the paid past of the sender mark, then forwards through the paid future of the receiving event. At 26 the former includes posting $406+18i$ and the latter reaches posting $411+18i$ or $412+18i$ according to priority. The payments of 26 to 17 at $406+18i$ and $413+18i$ are consecutive on this contact. Thus the **whole passage** lies between them in every consistent ordering. This is a comparison of recorded events, with no equal waiting assumption. On the [clock of 14](../../../third/README.md) the arrival can be either in the mark's gap or one tick later.

At $i=119$ the sender still marks posting 4255. The arrival is at issue count **1699** instead of 1700. Both events now admit 425 or 426 ticks at 26. The last pulse arrives at 1709. The regular rule fails near the end of the finite discharge.

The lasting shift was suggested by an independent calculation on shorter records and another budget. This is a native check on ten discharges, including the two priorities, with reversed traversal on every run. The 119-pulse interval and contact at 26 were identified afterwards. No timing input repeats once a pulse. The finite reserves continue to pay, the receivers share that supply and the extra unit can start the rhythm even on blank. The result supplies no independent rest-energy scale or conversion of a tick to elapsed seconds.

Run `python3 -IBS read.py` for the independent payment replay. With reference dependencies `python3 -IB acquire.py` repeats the native runs and compares the saved records.
