# A fixed clock comparison with reversed work distances

**Observer 69 buys six grants in both trials.** It gets exactly the same signed records through the second payment from 44. Every earlier payment feeding that comparison also agrees. Yet the work ruler says that the round trip through 96 is longer than the one over 27–44 in one trial and shorter in the other. The same reversal occurs in a separate comparison at 27. The two prices at a given location can tell us about the eventual work of settling a disturbance. Using them to time the early paths fails the test below.

This is level-indexed repair v0.1, the bounded Level 202 patch, seed 1477. We use register addresses on that patch. The final law remains open. The [earlier comparison](RANGE.md) changed the buyer's own funding. Here the buyer can take account of its funding, including the amount. The laboratory changes a purchase elsewhere.

## 2a · What the stations see

Return to the settled account after the original single grant from 27 cleared at 207. Pay one more grant to z and settle. On copies of the result, buy six separately at each end of three links. Compute their [work numerators](RANGE.md) from the six books. Divide by 18 and take the square root to get a work length.

| Earlier buyer z | Issues in that purchase | A, 27–44 | C, 69–96 | E, 46–71 |
| ---: | ---: | ---: | ---: | ---: |
| 307 | 0 | 12 | 12 | 12 |
| 313 | 0 | 11 | 11 | 13 |
| 115 | 1 | 11 | 12 | 14 |
| 127 | 7 | 12 | 11 | 14 |
| 268 | 3 | 12 | 13 | 12 |
| 229 | 1 | 13 | 13 | 12 |
| 67 | 83 | 12 | 11 | 14 |

**A silent change.** Neither 307 nor 313 sent any payment when funded. In both cases the later purchase at 27 cost six. After funding 307 the working stations made 382 issues on that purchase. After funding 313 they made 451. The extra 69 issues are observable in the later books. The early timing comparison remains unchanged.

## 2b · Compare two paths with the same endpoints

The numbers below refer to successive **payees** after the starting payment. The number sign gives the ordinal on that directed link. Each step is an immediate issue following the previous receipt. A payment with several possible predecessors gives comparisons with each of them. These are paths of comparisons. They do not assign a particular unit to an exit.

| Buyer | Start | First path | Second path |
| ---: | --- | --- | --- |
| 69 | 44 → 69 #1 | 96#2, 69#1, 44#3, 69#2 | 44#2, 27#1, 44#1, 69#2 |
| 27 | 12 → 27 #1 | 46#2, 71#1, 46#1, 27#2 | 44#2, 27#1, 46#3, 27#2 |

Trace the final receipt back through earlier local entries and through every matching payer, including the other receipts in those prefixes. For the first comparison this takes six stations, 27, 44, 69, 96, 98 and 129. For the second it takes 12, 27, 31, 44, 46 and 71. On the first six preparations the preliminary purchase never touches these sets. The original account is common. The new signed prefixes after the main purchase agree byte for byte within each comparison. The checker also compares intake, slot, burst width, payer, exit and the funded cuts. The earlier purchase at **67** changes both pasts even though its prices match 127. That control fails the isolation test as planned.

Suppose that the time between payments adds the following contributions.

* Handling repeats on identical local records through the issue, with the matched current arguments and funding. This allows different delays for different exits, payers and earlier histories.
* Each directed leg has a travel time. The sum for a leg and its reverse increases strictly with that leg's work length within each preparation. The function can change between preparations.
* Fixed offsets for dating contacts are allowed. They cancel between paths with the same endpoints.

The first pair uses the same legs between 44 and 69 once each way. After they cancel, the travel difference is the round trip over C minus that over A. The handling difference is fixed by the identical records. Both paths give the same total interval, so the travel difference must have the same sign across trials. But **C exceeds A after 268 and falls below A after 127**. For the second pair the common legs join 27 and 46. Now **E exceeds A after 313 and falls below A after 229**. Even the sign fails. No speed calibration enters either contradiction.

This excludes the combination above on these comparisons. It leaves a different ruler, nonadditive delays and additional inputs to handling open. For instance, conditioning handling on the later results of the work assays would distinguish the preparations. That would require a source of information outside the signed pasts tested here. A work distance can still be useful as an estimate on other scales.

## 1 · Why the issue counts were predictable

From earlier releases at six, twelve and 97 grants, a station touched by any purchase, receipt or issue ends with one resident. Subtract the grants and receipts and add the issues to recover its opening holding. Its first issue tells which door opened first. Check each subsequent issue against the cyclic order. This gives holdings for 272 stations and first doors for 233. Every step used by the forecast has a known holding and every step that issues has a known door.

One extra grant after settlement can only follow successive ready doors until it reaches a vacancy or collector. After an earlier purchase it must start on the doors left by that purchase. A receiver which caught a grant without issuing now has a resident. We keep that zero count in the books.

Why can we put the extra grant **last** in the calculation? Consider two legal clearances of a common funded opening. Stop the first just before some station would exceed the second clearance's final issue count there for the first time. At that station the outgoing count agrees with the settled one. Every other station has issued at most its final count, hence sent at most its final number to this station by the fixed door order. The station therefore has at most its settled holding. It cannot issue, a contradiction. Interchange the clearances to get equality. A sequence of purchases is a legal clearance with all the grants available initially, since leaving a future grant unused cannot make a performed issue illegal. This argument concerns issue counts alone.

Thus for each buyer we can add the issues of a final one-grant trip to the earlier six-grant record and subtract those of the one-grant trip taken first. The [advance plan](REMOTE_PLAN.md) selected one case from each of six predicted outcomes on 204 eligible addresses and added the nearby control. All 42 later issue vectors agreed at every station, including the cases with no prior issues. This is a finite test on selected cases.

Run `python -IBS remote_check.py` on the [books](remote.json.gz). For an independent acquisition run `python -IB remote.py` in the native environment. Both service orders agree. SHA-256 is `396c5e5f6a41c9bc520442f3e5478e095aaaa9668721503d5b586a499a2245f7`.
