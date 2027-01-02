# What does one pulse buy?

**2a and 2b · OW-03 and OW-30.** On seven starts, each pulse predicts **one less unit needed at 11 and one more at 14** for exactly the same job. Both can actually buy the job. The pulse detector at 18 does not receive an extra unit with each mark. Buying earlier jobs can change the later signal and even make a later job free.

[Forecast before acquisition](https://github.com/FloatingPragma/observer-patch-holography/blob/d072f1e438df62b8ca08feb066cf6253c38980d5/model/candidate_laws/level_indexed_repair/openwave/anchor_test/full_opening/exits/rhythm/frequency/exchange/PLAN.md) · [Signed books](books.json.gz) · [Check](read.py) · [Service and job calculation](meter.py) · [Native acquisition](acquire.py)

## Two observers, one job

On complete Level 0 opening 1744, placement 1, stock four, clear the listed preparation grants separately. Load 264 or 426 units at 1 and give 0 another 264 when its new receipts reach two. Nobody gets a grant at 32. At the end of the first intake reaching its named receipt count, each observer must **pay all three neighbours before another receipt**. Test the permitted extra grants of zero, one and two on fresh copies and check the corresponding deliveries. A grant itself adds no receipt to the observer clock.

B and A name two opportunities in that order. The first two price columns use B. The next two use A. The table gives **separate prices**, the fewest added units that actually buy the job on fresh copies. The last column instead minimizes the total needed for all four jobs together on one copy.

| Preparation | 11 at 153 | 14 at 123 | 11 at 162 | 14 at 129 | All four together |
|---|---:|---:|---:|---:|---:|
| Blank | 1 | 1 | 1 | 0 | 3 |
| 34 | 1 | 1 | 0 | 1 | 3 |
| 37 or either order of 33 and 37 | 0 | 2 | 1 | 0 | 2 |
| Either order of 34 and 37 | 0 | 2 | 0 | 1 | 2 |

For example, after 37 the intake crossing 153 at 11 ends with 155 receipts and 152 issues. All three payments can go out. At 14 the intake crossing 123 ends with 123 receipts and 122 issues. One payment can go out, so two more units must be supplied. With blank, both observers have two payments available. The initial resident at each must stay. Each new unsigned unit above that floor can fund one issue. All prices use observer receipts and the resulting paid contacts.

Repeat six turns later by adding 90 receipts at 11 and 72 at 14. All **224 separate prices** agreed, counting seven starts, two loads, two receipt priorities, two turns and four jobs. These are deterministic repetitions. The [earlier 80-sign test](../third/forecast/README.md) selected the seven starts. The job clocks came from earlier unperturbed records.

## Which payment changed?

On untouched releases the [two pulse detectors](../README.md) mark B for the 37 group, A for 34 and both on the pair. For B, payment 30 from 29 to 14 arrives after 119 issues at 14 instead of 121. Payment 41 from 14 to 11 arrives after 152 issues at 11 instead of 154. For A, payment 43 from 14 to 11 arrives after 160 issues at 11 instead of 162. These are differences in when an existing payment arrives.

On all **64 marked passages**, both the mark at 11 and its arrival at 18 fall in one gap of payments from 14 to 11. B falls between payments 41 and 42, A between 43 and 44. On turn j add 4j to these ordinals. The checker proves the brackets from local order and matching issues to receipts. It never sets a duration per payment.

At 18 the 51st payment from 11 lets it pay once before the next receipt, whether B was marked or quiet. The 54th leaves it able to pay three times with or without A on the four basic preparations. On the two orders of 33 and 37 the count there is two. Thus the opposed prices at 11 and 14 do not establish transport of a conserved pulse energy to 18.

## What happens if both observers spend?

The checker exhausts all 81 combinations of grants at the four gates. On either opportunity by itself, the separate prices also give the unique cheapest purchase for both workers together. The four separate prices always sum to three and always suffice. **With 37 present, two units at 14 on B alone suffice for all four jobs.** That is the unique cheapest list for those five starts. On 34 alone, grants of 1 and 2 on B also buy all four, tying the separate list.

The purchases change what 18 reports. On blank, one unit at 11 on B gives a mark at 127 issues. On 34, buying at all four separate prices removes the mark in this window. On 37 the cheapest purchase adds a mark on payment 54 after 127 issues. Add 33 in either order and that same payment is marked at **128**. The one-issue shift is already present on the unmarked payment before intervention.

**Can 14 tell the difference?** Compare 37 with either order of 33 and 37. With no grants at the four gates, 14's entire signed book agrees through the recorded prefix of 364 entries. Give 14 just **one** unit on B. Entry 263 is an issue on 37 and a receipt with 33 added. Every per-contact total still agrees. The date of payment 54 at 18 is in the causal past of entry 263. This is a later reading. Including the 34 and 37 pair breaks this decoder. These comparisons were found after acquisition.

## How far do the prices transfer?

Try every unordered start with zero, one or two grants including repeats. Complete clearances commute for the next ports and the release begins with just 1 active. A reversal of intake priority permutes receipts within each intake. The prices and the two detectors are unchanged. This finite calculation uses 264 each and the first turn. Without grants at the gates, 11 and 14 exhaust each intake before another. Three minus the unassisted payout gives the fresh price.

| Pulse windows matching four consecutive turns | Starts | All four prices right |
|---|---:|---:|
| 18 alone, including silence | 412 of 780 | 51 |
| 11 and 18 on the same marked payments, including silence | 264 of 780 | 47 |
| Both, requiring at least one mark | 22 of 780 | 9 |

The four B marks agree at both ends after 13, after 23 then 34 and after two grants at 34. Their price lists are respectively (0,1,1,2), (0,2,0,1) and (0,2,0,1), all different from the predicted B list. Two grants at 37 give a different mark date, 126. Pulse dates alone cannot select the price conversion.

Run `python3 -IBS read.py` here. The reader reconstructs all 584 recorded prefixes through 180 or 252 outgoing payments at 18. The reserves still pay in full. A larger load at 1 cannot affect these prefixes while both reserves can pay in full. With simulator dependencies use `python3 -IB acquire.py` to repeat every purchase and control under both traversal directions. The comparison tests immediate spending power in a funded release. Free phase evolution, mass and wavelength remain open.
