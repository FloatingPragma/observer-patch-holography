# The price of repeating a payment history

**2a and 2b.** The [two timing assignments](durations/README.md) price F's issues and receipts at (8,8) or (12,4). Each fits the order of every individual release. Ask whether they also allow Y to assign the same elapsed time to the same local payment history on two copies. Keep the elapsed duration of **one early transfer** the same. Allow all later transits and waits to vary.

## One comparison on F 663005 and Y 662980

Use the two [ordinary](books.json.gz) and [one-unit](odd.json.gz) records 00 and 00f. Count operations from one. F3 pays Y1 before the extra unit arrives after F's 16th P receipt. Use F3 as a common local reference on the copies. On both, Y's first 42 payment codes coincide. The following matched events have strict order.

| Copy | Measured order |
|---|---|
| Free | F123 → Y41 < Y42 → F125 |
| One unit | F121 → Y41 < Y42 → F122 |

If Y1 to Y41 has the same duration in both, the free F123 must be **earlier** than the paid F122. Subtract F's free time to the launch from its paid time to the return. Each price is charged at completion of the corresponding code. Let $c_i$ be the time charged to code i. The change in counts is $(0,0,0,1,-1,-1)$, so

$$c_3-c_4-c_5>0.$$

Both clocks give a negative difference, respectively −8 and −4. If the early transit transfers and the F prices hold, Y1 to Y41 must shorten by **more** than 8 or 4 respectively. Those numbers omit two positive transits and Y's positive local turnaround. The comparison prices no extra time for the supplied grant. An extra grant duration would enter the inequality as another term.

## Scope of the exclusion

Match all sixteen openings across the two orders at each placement. For Y receipts 19 through 66 select each followed immediately by a reply to F. All 32 pairs have the same first 152 Y payment codes within each pair and the same first F launch index. Among the 512 comparisons, 256 give the negative difference above. On the other 256 the count difference is one receipt of code 3 plus one issue. At F 1727667 the first case occurs for example on opening 01, with F112 → Y37 < Y38 on the free copy and Y38 → F111 on the paid copy.

Unequal receipt prices need not fail. Give code 3 price 12 and all other codes price 4. For each Y receipt take the later of its two F launch times plus one, then issue one unit of time later. The [checker](prefix.py) verifies strict travel and local order through Y operation 152 on each pair. This is a control for the F–Y comparison alone.

The [new marked experiment](../enclosure/README.md) removes even the early anchor for its own preparations. In both tests the distinction matters between the payment codes and the further information actually brought by a comparison with another observer. A reading on the codes can fail even when a reading using the delivered marks remains possible.

Run `python3 -IBS prefix.py` here. The [parent replay](read.py) independently checks the settlement and grant timing of the two archives.
