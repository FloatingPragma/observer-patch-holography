# How long did 46 wait before replying?

**2a and 2b · OPH-09 and OW-27.** Observer 5 records exactly the same 223 payments and receipts in two experiments. At receipt 258 it has heard count 187 from observer 46. At receipt 259 it has heard 190 in both experiments. **Did 46 receive the signal on count 188 or 189?** The answer changes how many more receipts 46 had before sending its reply. Two copies with opposite reading orders recover that wait, even after hiding the dispatches in both copies.

## Where the return changed

Use the [bounded Level 202 opening](../PLAN.md), seed 1477, q97, after 18’s receipt 57. Take A with one unit moved from 46 to 14. Move one more between 31 and 50. The outgoing and incoming payments below are matched by number on each directed link since the opening. The first leg is 5’s 38th payment to 12. The middle trip between 27 and 46 uses their 37th payment in each direction. The other legs also use the 38th.

| Receiving observer and next destination | From 31 to 50 | From 50 to 31 |
|---|---:|---:|
| 12 receives from 5 and sends to 27 | 258 → 258 | 258 → 258 |
| 27 to 46 | 207 → 208 | 207 → 208 |
| 46 back to 27 | **188 → 190** | **189 → 190** |
| 27 back to 12 | 209 → 209 | 209 → 209 |
| 12 back to 5 | 259 → 259 | 259 → 259 |

Every row uses that reader’s own receipt count. Zero means no intervening receipt. Each link has the required causal order. The route need not be the only route. At 46, receipt 188 in the second run belongs to the previous payment from 27. It carries count 253 from 5. In the first run receipt 188 already carries 258. At 5 the last nine marks through 258 match, but the earlier mark at 249 distinguishes the two runs, 178 versus 180.

**How the pair was found.** The [forecast at 5](PLAN.md) used whether 5 already knew mark 187 two receipts earlier. Of 120 new purchases, 15 had the specified prefix. All 15 sent to 12 and 12 got the expected next receipt. Nine predicted the next mark correctly, seven predicted the reciprocal count correctly and seven got both right. Six of the twelve predicted inner enclosures and one of the three outer ones held. Always choosing the same branch would have scored six or one. The 120 signed book pairs were distinct and so were the 15 prefixes including all earlier marks. This rules out the short forecast. The pair above was selected afterwards.

## A wait that the receiver can bound

In the [second experiment](WAIT_PLAN.md) 46 starts at credit 86 with one retained unit, receives a grant $g$ of six or seven and pays in the cycle 31, 27, 71. Its $j$th payment to 27 is issue $3j-1$. It first becomes affordable at receipt

$$p=86+3j-1-g.$$

Consider the $j$th arrival from 27 at receipt $k<p$ after the opening funds have cleared. Observer 46 can immediately predict at least $p-k$ more receipts before the matching dispatch, if made. From then on at most three payments arrive per intake and up to three can be paid out before the next intake. The dispatch therefore follows the last receipt in the group containing $p$, between $p$ and $p+2$. If the book ends below $p$, the dispatch is absent. This last test requires the final tally.

On **192 new purchases**, 75 had qualifying arrivals. All 383 completed comparisons met the bound. Another 15 never reached funding. The dispatch followed $p$ directly in 282 cases and one receipt later in 101. In A with 31 funding 27 and no first move, payment 24 arrived at 149, became affordable at 150 and left after 151. Assigning the first affordable count as the dispatch count fails.

| 37th arrival at 46 | Funding count | Sent at funding | Missing |
|---:|---:|---:|---:|
| 187 | 189 | 4 | 0 |
| 187 | 190 | 0 | 1 |
| 188 | 189 | 15 | 0 |
| 188 | 190 | 22 | 8 |

## Recover the dispatch without reading it

Within an intake 46 hears distinct payers in priority order 27, 31, 71. A nonincrease forces a break. The longest increasing sequence from $p$ bounds the remaining receipts before dispatch. The [single-copy check](wait.py) fixes 250 dispatch positions, 215 even when the book continues past $p$. The other 133 need a tighter check.

Use the [paired experiment](REVERSE_PLAN.md). Reverse only 46’s intake priority on a matched copy. It spends according to its stock and next exit. Reordering a group preserves both, so induction preserves the groups and every outgoing position. Both service traversals agree. The rest of the signed books stay unchanged.

1. At the next undecoded position compare the incoming payers. Equal names force a singleton because the second list reverses the first inside each group.
2. Different names give the two ends. If the next ordinary name is the other end, take a pair. Otherwise take all three.
3. Charge every later issue to the end of the group that funds it. The two incoming lists suffice even to check when the initial funds have cleared. After $b$ groups totalling $m$ receipts there have been at least $b$ opportunities to spend before the next group. If $3b\ge g+m$, either the available balance was spent earlier or all of it has now been spent. Each later group clears in one opportunity. This last eligibility test was derived after the first comparison.

This recovers **all 383 dispatch positions**, including the remaining 133, with the 15 absences unchanged. The same argument gives **8,009** later payments at 46, including the tested 383. Of these 2,712 go to 31, 2,665 to 27 and 2,632 to 71. Applying the rule at 27 to the earlier nine paired preparations recovers 306 positions, 201 after keeping only A and B because C repeats A. Finally, reversing the three relay orders together recovers the five local waits in the table on both selected runs.

## Which part of a wait depends on reading order?

Keep the same 383 directed ordinals selected on ordinary priority. Observer 46 first reads 27’s payment at the start of its group. In the reversed copy it reads that payment last. The dispatch count stays fixed. The wait in individual receipts stays the same 166 times, falls by one 127 times and falls by two 90 times. In **178 cases** a positive wait becomes zero. Selecting positive waits again after reversal would hide this effect.

Counting from the close of the arrival group removes this dependence. For the five waits in each column at the top, every arrival is a singleton. The change from two receipts to one on swapping the buyers therefore survives this control. This check uses the reversed records retrospectively.

**Scope.** The opposite reading order requires a controlled copy. The calculation reconstructs the receipt count at dispatch. The five waits use different observers’ units and cannot simply be summed. A gap with no additional receipt can still contain a physical delay. Measuring the duration of those fractions and comparing a second signal remain necessary for a travel time or gravitational interpretation.

**Replay.** Run **python3 -IBS read.py**, **python3 -IBS wait.py** and **python3 -IBS relay.py** here. The [forecast reader](read.py) checks the [120 openings](returns.json.gz), the [wait reader](wait.py) uses the [192 purchases](wait.json.gz) and their [reversed copies](reverse.json.gz), and the [relay reader](relay.py) checks the [three-reader control](relay.json.gz). With simulation dependencies, run [acquire.py](acquire.py) once with no arguments, once with **--wait** and once with **--turn**, then [relay_native.py](relay_native.py). Each compares new measurements against the saved records.
