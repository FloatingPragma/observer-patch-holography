# Can a fourth reading reveal how the observers chose the wait?

**2a · Yes.** On positive L ask all four readers for U. B keeps just its first receipt on trial four. At outlet 32670733 on the width-five detector, B reads mask 7 on **270,336 of 524,288 starts** with the waits below. Every predetermined schedule gives **262,144**. Yet the product Z of all four readers' signs has exactly the probabilities of eight independent trials. B can detect the frequency difference over the full census without seeing the wait or the other answers.

[Waiting rule](waits.json) · [Signed source books](../long.json.gz) · [Detector](../../../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/four/README.md) · [Check](check.py) · [Change B's question](CHALLENGE.md)

## The comparison

Make one deposit of 1,760,000 at 7 on the [two placements](../README.md#protocol-and-evidence), seed 1477. Number observer 0's receipts from 7 starting at one. Keep every starting receipt 513 through 524,800 once on each book. Use separate copies of the detector, the original conversion to a nine-bit word and the four first U masks. Mask 7 is negative, mask 3 positive. Record 1 for a positive product, 0 otherwise. After each trial look up the next gap using only the string of products so far. The first two gaps are always 1,233 and 1,376. The last two products then choose the third gap.

| Second and third products | Gap to the fourth | Starts | B reads 7 on trial four |
|---|---:|---:|---:|
| 00 | 1,339 | 294,912 | 147,456 |
| 01 | 1,239 | 98,304 | 49,152 |
| 10 | 1,239 | 98,304 | 49,152 |
| 11 | 1,240 | 32,768 | 24,576 |

The excess of 8,192 comes entirely from 11. Even there the fourth product is positive on exactly one quarter of starts for either first sign. The [earlier adaptive rule](../README.md) gives B **258,560** fourth negatives on these same books, a change in the opposite direction.

The starting phases cover each residue exactly once. A fixed displacement translates that full set. The measured B response gives mask 7 on half the phases, so any mixture of such offsets independent of the starting phase also predicts probability $1/2$. With this rule it is $33/64$. The first three readings use fixed offsets. The fourth is the earliest possible change of a single-trial marginal for this rule. With the same census, absolute error below $1/128$ in each fourth-trial frequency would leave the two intervals disjoint. This bound concerns the final readout only. Changing earlier decisions could change the sampled marks.

All 255 conditional positive fractions through trial eight are $1/4$. At nine every string differs from its independent count by two, attaining the [minimum total variation error](../README.md#why-nine-cannot-be-exact) of $1/1024$. The largest displacement is 161,591, within the recorded tail of 169,065. The [search](design.py) tries eligible gaps from 1,233 upward, reserving the minimum for all later steps. It backs up when either possible sign leaves no continuation. One full sign period suffices at each node since a longer gap with the same residue only spends more of the remaining budget.

## How early can a reply arrive?

Start at 0's receipt $n$ from 7. For each of the other 20 passive workers require a directed chain of payments out from that event and back via that worker, with each next issue after the previous receipt in the local book. Take the earliest subsequent feeder mark at 0 by which **all** these returns are in its past. Call it $R(n)$. Launch a second round at that mark. The table gives the least and greatest differences in 0's receipts from 7 over **every** $n$ from 513 through 686,391, including all possible reading positions.

| Level and receiving priority | Registered peer alone | $R(n)-n$ | $R(R(n))-n$ | First start attaining each full maximum |
|---|---:|---:|---:|---:|
| 2 ordinary | 83 · 7–246 | 87–610 | 610–1,203 | 999 and 2,182 |
| 2 reversed | 83 · 6–245 | 86–609 | 609–1,202 | 999 and 2,182 |
| bounded 202 ordinary | 61 · 7–244 | 89–615 | 613–1,207 | 49,461 and 42,954 |
| bounded 202 reversed | 61 · 8–245 | 90–616 | 614–1,208 | 49,461 and 42,954 |

The first one-receipt gap of the earlier rule never allowed a full round. That gap was unconditional, so this fact alone poses no obstacle to making that choice. The present rule allows two rounds even on the shortest gap, leaving at least 25 more receipts.

**Reconstructing the full return.** A worker numbers receipts from its parent. On each issue to a child write down the latest such number. At a leaf every return to the parent can attest to all preceding arrivals. At an internal worker use the latest return from each child. Translate the child's confirmed count through the list of issues to it, then take the minimum over children. This is exactly the latest parent arrival with a return from the whole subtree. Each subtree has only one incoming route, and the matching issue and receipt on a directed edge have the same ordinal. The latest return includes all earlier local history. Induction gives both necessity and sufficiency. At the root use the feeder as parent. Invert the resulting nondecreasing list to get $R$. The collector has no outgoing route.

**Independent live clock check.** Register 0 and 83 or 61 as the two readers, once per placement and priority, in both service traversals. All signed books remain identical. At every receipt the engine delivers the latest known credit of the other reader. Compare both complete streams to propagation along the unique path, with [digests](marks.json) over unsigned 32-bit little-endian credits, 0's stream first. At a feeder mark take the peer credit delivered to 0, then look up what 0 credit had reached that peer by that credit. This two-book comparison checks the round through that peer. The full tree calculation uses signed ancestry, without registering twenty simultaneous channels.

**What remains open.** A causal route establishes when information could arrive. The registered marks carry clock counts. The detector and source releases are separate. Their conversion, the timing policy and equal counting of overlapping starts are laboratory choices. Demonstrating transmission of a U mask to 0 and letting a late change of setting affect which payment is used would test actual feedback. A controller given the source phase and the settings could otherwise precompute the same waits. The comparison supplies neither new source randomness nor a calibration to elapsed physical time.

Run `python3 -IBS check.py` for all signed books, clock digests and outcome counts. With NumPy run `python3 -IB design.py` to regenerate the decisions and `python3 -IB acquire.py` to repeat the native registrations.
