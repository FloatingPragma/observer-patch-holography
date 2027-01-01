# Three units at 233’s sixth receipt, twice

**2a and 2b · moved q97 A and B · both priorities at 27.** Funding recorded only by the observer’s receipt number can hide a difference that matters for [the handoff counts](README.md). In two existing experiments 233 takes three extra units while its receipt count is six. Its first 13 signed entries agree. **Whether 233 had already paid 280 when funded separates the two service groupings.** This fact is local. There is no need for a date at another observer.

## The smallest distinction at 233

Use the [three-unit response](../../fork/README.md) and the [separate launch](../../fork/WAVE.md). Count 233’s receipts continuously from the original purchase. The separate archive starts its receipt count afresh after clearance, so its grant at local zero is at six on the combined book.

| Local entry of 233 | 10 | 11 | 12 | 13 | 14 |
|---|---|---|---|---|---|
| Response to receipt 6 | Receive from 186 | Pay 280 | Pay 186 | Pay 284 | Receive from 284 |
| Launch after clearance | Receive from 186 | Pay 280 | Pay 186 | Pay 284 | Pay 280 |

* **Early grant.** The grant follows entry 10 and precedes 11. Entries 11, 12 and 13 belong to the same service.
* **Late grant.** The grant follows 11. Entries 12, 13 and 14 belong to the same service. At 280, receipt 4 from entry 11 and receipt 5 from entry 14 are distinct closes with a payment to 337 in between.

**Why one bit matters.** At entry 12, ask 233 whether it paid 280 and 186 in the same service. Supply the signed local prefix and the amounts and receipt counts of grants so far. Erase when each grant fell among the issues. Both inputs are identical, even through entry 13, and the answers differ. No function of that input can answer both cases. One bit recording whether 11 preceded the grant suffices on this pair. An observer watching the funding can keep this bit. The archived intervention protocols supply the ordering.

There is also a restriction on live labels. Require the same label within a service, a fixed increment on delivery to 280, and strictly increasing labels at 280’s consecutive closes. A reader given only the signed prefixes, with no grant information, would issue the same first 13 labels in both cases. The early grant requires equal labels at 11 and 12. The late grant requires different labels at 11 and 14, with 12 equal to 14. This is impossible. The argument concerns these label requirements. Other physical clocks remain possible.

## Testing the two counts separately

Use $H$ for the longest handoff chain and $D$ for the count that advances by two before a fourth consecutive issue. The [original proof](README.md#why-the-correction-works) extends to extra grants made on receipt, before the receiver’s next opportunity. A receipt resets the run. Any subsequent fourth issue without an intervening receipt still requires another opportunity with stock carried over. The proof needs no amount or grant signal for these additions.

**76 purchases.** Use the two openings, both priorities, and all 19 [intervention settings](../../fork/check.py) including the unextended books. $D$ gives unit difference on all 523,606 selected arrows and strictly increasing dates for all 408,812 gaps. Both counters retain every old entry. On each original purchase, $D$ reproduces the [circuit-transfer table](../../fork/intervals.json.gz) for all 3,616 or 3,586 earlier gaps, in units of two increments per round.

Add $n$ units on receipt 6 of 233. These results hold separately on each opening and priority.

| $n$ | Selected arrows with $H$ difference other than one | Closes where $H$ and $D$ differ | Local gaps where they differ |
|---:|---:|---:|---:|
| 1 through 4 | 0 | 0 | 0 |
| 5 | 0 | 6 | 8 |
| 6 | 1 | 15 | 16 |
| 12 | 4 | 48 | 36 |
| 40 | 6 | 47 | 45 |
| 320 | 7 | 48 | 47 |

Five is the first failure on this menu. On 280’s closes 5 and 6, $H$ ties while $D$ advances by two. Checking only the selected arrows would miss the failure.

With six units the disagreement survives arbitrary origins and constant positive conversions per observer. On three matches from 79 to 52 the $H$ pairs are $(10,11)$, $(20,21)$ and $(312,315)$ on A or $(302,305)$ on B. They connect receipts 21 to 38, 24 to 42 and 48 to 74 respectively. For a repeatable directed delay the first two force equal conversion factors by subtraction. The last has raw difference three instead of one. A constant difference of origins cancels when comparing the matches. This excludes the raw counts as affine dates under repeatability.

## When 233 alone starts again

In the [eight follow-ups](../../fork/returns.json.gz) 233 alone starts paying after clearance. The 207 participants request the shortfall to three on their first intake or their first two intakes. Start a new count at launch. Both rules agree on all 156,434 retained closes. With two requests allowed, each participant’s first two closes differ by two. What happens if the observer keeps counting straight through the launch?

**Unmarked $H$.** All later close labels agree with a fresh start up to the old label of 233, equal to 298 on A and 288 on B. But this ties closes 4 and 5 at 280 across the launch.

**Unmarked $D$.** At 233 the old book ends in one issue. Without a fresh run, the three new issues carry relative labels $0,0,2$. The following three receipts read $2,4,2$. The last goes backwards. Across the eight books 3,868 selected arrows in the follow-ups lose their unit difference, 5,828 local gaps inside the follow-ups change and 2,126 local steps go backwards.

**One local signal suffices for $D$.** At the separate launch, clear only 233’s issue run and advance its label by two. All other participants first receive, replacing their labels. Induction on the matched entries gives the fresh labels plus 233’s new starting value throughout. With zero advance, the smallest difference from a returning reader’s old last label to its first new one is zero, attained at 280. With two it is positive everywhere. The choice of two is a witness preserving lane parity. The records give no duration for the pause.

Run `python3 -IBS extras.py` here. The [stdlib replay](extras.py) checks the archived settings and both counters. These are retrospective tests of the labels derived from the books. The counter field was not carried in the archived payments. Agreement with the circuit table tests consistency with the same service rule. Physical durations and transfer under changed load still require an independent comparison.
