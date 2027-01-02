# One more receipt changes the question that 19 can answer

**2a and 2b · Level-indexed repair v0.1, bounded Level 202, seed 1486.** Observer 19 can tell which of two routes the initial unit took. Changing a relative phase leaves **19's entire local book** unchanged for either route when relay 8 waits 69 receipts. With a wait of 68, 19 reads the phase at receipt 44 and the route at 49 in the example. Together they identify the command. Both probes cost one unit. The route reading agrees on each individual trial, so the comparison needs no fair source.

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=one-more-receipt) · [First runs](question.json.gz) · [Follow-up and controls](follow_question.json.gz) · [Acquisition and checks](question.py)

## What 19 sees

Each sponsor counts a turn per three issues. A report gives the largest receipt count known from the other sponsor. Find the first gap of one turn between returns. Call the receipt ending it the reference. In this example it is receipt 21 for 19.

* At **23 receipts after the reference**, record the gap from the preceding return.
* At **28 receipts after the reference**, check how much the report from 40 increased since the preceding return.

| Initial unit | Command | Gap with wait 68 | Gap with wait 69 | Report increase with either wait |
|---|---|---:|---:|---:|
| Directly to 10 | Hold | 1 | 2 | 1 |
| Directly to 10 | Switch | 2 | 2 | 1 |
| Via 3 | Hold | 2 | 2 | 0 |
| Via 3 | Switch | 1 | 2 | 0 |

With wait 68, a gap of two and an increase of one mean **direct, switch**. Compare the two bits in the table to distinguish all four preparations. With wait 69 the gap is always two. The earlier report from 40 is included in all these comparisons.

## What changed at the source?

Use the [switch opening](SWITCH.md#a-trial-with-no-change-of-starting-doors) 01100010 in order 19, 8, 21, 38, 23, 10, 3, 40. Each has one unit except 10, initially empty. Add a single unit at 10 or at 3. In the second case 3 pays 10. That payment counts as 10's first receipt. Give 19 another 600 units, then give 40 another 600 after 19's first three issues.

Read the gap on 10's own receipts from paying 23 to paying 3. Each destination recurs after three receipts in the four intervals checked. A gap of three means alignment modulo the cycle, a gap of one means a shift of one third. On receipt 18 the last complete gap is one for the direct route and three for the other.

Workers 10 and 3 make a first purchase each after reaching 30 receipts. For hold each buys two units. For switch they use their own gaps at receipt 18 under the [local rule](SWITCH.md#how-the-two-neighbours-decide). Check again at 10's receipt 54. Hold preserves the original gap and switch exchanges one and three. At 66 each buys **four minus its own first purchase**, with no second command. Each has now bought four units.

Relay 8 groups incoming payments between runs of issues. Wait for the first three successive groups of size two. From the end of the third count another 68 or 69 receipts. Make one purchase at the end of the first group reaching the threshold, before service. The laboratory supplies the funding and instructions. The trigger reads neither worker's journal.

## How the difference reaches 19

The three groups end at 8's receipt 63 in the example. With gap one at 10, the groups reach 131 and then 134 at 8. With gap three, a group reaches 133, crossing both thresholds. The reader matches the 44th payment from 8 to 19 by its ordinal. It leaves in the group of the purchase. Only the earlier probe with gap one gives a return on turn 87. The other three combinations give turn 88. Receipt 49 is on turn 96 throughout.

Observer 40 can independently tell which phase 10 measured. From its own first one-turn gap, wait two more receipts. The report from 19 increases by zero for gap one and one for gap three. This reading uses no comparison of clock origins. It also explains why a claim about 19 alone cannot be extended to everyone pooling books.

On a copy stopped just after 19's receipt 44, let only 19 buy further issues until the first refusal. The early return allows **383** issues and the later return **380**. The turn saved three issues. At receipt 49 all four preparations allow 361. This tests work capacity in payment units. It gives no independent conversion to excitation energy.

## Which probabilities are preserved?

Write a = 1 for the route via 3 and c = 1 for switch. The gap at 10 after the first purchase is three precisely when x = a XOR c is one. In either probe the final report increase at 19 is 1 − a. With wait 68 its earlier gap is 1 + x.

At fixed schedule and priority all eight books at 19 agree from the opening through receipt 43. With wait 69 all four agree through 48, and for each fixed route the two commands give identical books through all 160 turns. This includes every signed contact, local grant, date and retained partner report. The reader checks both reconstructed prefixes and digests of the expanded native journals.

Consequently, if the conditional chance of the route via 3 given the common prior record is p, the chance of a zero increase is p for either command, for **every p**. Any unchanged distribution over routes gives the same distribution of complete books with wait 69. No prior is inferred. The statement holds separately at each schedule, even with different biases there. If the command changes how the initial route is chosen the premise fails.

With wait 68, conditioning on the extra gap can change the odds. Given the command it determines the route before the final report. A controller with memory suffices. If one proposed that a single quantum system alone carried all four preparations to one fixed measuring procedure, its four perfectly distinguished inputs would need mutually orthogonal supports. Indeed each certain outcome's effect is one on its own support and zero on the other three. That would require dimension at least four. The apparatus has continuing interactions and memory. This test establishes neither an isolated qubit nor a Born probability.

## Predictions and controls

The first schedule came from inspecting a simplified calculation. Shift the workers' purchase thresholds and the second gap check by 3s receipts, keeping the initial gap check at 18. We forecast that the relay threshold shifts by 6s, sponsor receipt numbers and reports by 2s, and turn numbers by 4s. Stopped capacity then falls by 10s. The first 48 native trials used explicit relay thresholds 131 + 6s and 132 + 6s for s = 0, 4, 13. The prediction preceded the shifted runs.

We then identified the three groups at 8. Using that local trigger reproduced all 48 trials. Predictions using the trigger also passed on new shifts 1, 5, 9 and 15. In total **112 active histories, 112 controls and 448 stopped purchases** passed under both service traversals and both receipt priorities. Replays of the first 48 are counted once. These are related schedules at one opening. The [recount](phase_clock.py) finds 84 distinct sets of eight payment books among the 112 active settings, 36 among the first 48, and 196 among all 224. When 10's gap is three, both probe thresholds fall in the same intake. [Reading 38 with 23](PHASE_CLOCK.md) gives a phase test even with no probe at 8.

* **No purchase at 8.** All four complete books at 19 agree through 160 turns at each schedule and priority.
* **Wait 59.** The early date ceases to distinguish the phase. The next report singles out the direct hold, leaving three possible full books.

Run `python3 -IBS question.py` here. With simulator dependencies, `python3 -IB question.py --native` repeats both traversals including the stopped purchases.
