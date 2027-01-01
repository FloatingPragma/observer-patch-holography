# Can two observers find the start of a round?

**2a and 2b · Bounded Level 202, seed 1486.** Sometimes five period pairs suffice. Neither observer’s period sequence alone can ever force the answer on the unrestricted alternating menu. The same limitation holds for a sequence reporting only whether the two periods differ.

[Two native releases](offset.json.gz) · [Reader and proof](offset.py) · [Round experiment](README.md) · [Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=round-start)

## Withhold the funding list

As in the [round experiment](README.md), 19 and 40 count turns of three issues on their own clocks. Each reads a return period over twenty turns every 64 turns. Give the readers matched excerpts of these periods. They know the cadence, the alignment of the windows across observers and the alternating rule. Withhold the opening, original indices and all grant records. Which operation came immediately after the first window of the excerpt? Funding **one** worker starts a round and funding **five** finishes one. Every worker choice is allowed at each step.

Use 0 for two periods of four, 1 for only 19 short, 2 for only 40 short and 3 for two periods of two. Here is the number of possible starting labels and worker choice sequences combined, counting each path once.

| Excerpt | One first | Five first |
|---|---:|---:|
| 0132 or 0231, each | 9 | 17 |
| 01320 or 02310, each | 0 | 8 |
| 01323 or 02313, each | 31 | 31 |

For example, on 01320 both periods are initially long. First 19 becomes short, then both, then just 40. When both become long again, the observers can infer that the first window was **halfway through a round**. If both become short instead, both interpretations remain possible. All four five-window examples give the same unequal-period pattern 01010. These path counts are logical alternatives. No probability distribution over laboratory commands enters this decision.

## Check on a single history

Give 8 two extra opening units and 21 one. Cycle through the following worker list. At even positions starting at zero fund the named worker, at odd positions fund all except that worker.

```text
3 10 8 21 10 3 38 3 8 8 8 8 3 8 3 38 23 3 10 38 3 23
```

The label returns after 22 operations. Use the first 99 operations of the repeated list and the same receipt thresholds, budget and 100 windows as before. Each priority and both native traversals give this first block of periods.

```text
01323 01320 2 02310 02313 2
```

The two decisive words start at windows 5 and 11. The controls start at 0 and 16. All four appear in each of four complete blocks of the same release. The schedule was chosen to produce the comparison. Its indices are used to check the answer only.

## Why five and why two observers?

The [finite closure](closure.py) gives the period pair at each of 80 labels, and each operation adds or subtracts one of the six [increments](README.md#why-can-so-few-answers-suffice). Keep two sets of compatible labels, one for each possible initial order. Filter by the first reading. At each next window take every allowed step in the current direction for each set, reverse the directions for the next step, and retain only labels with the observed reading. A single empty set decides the question.

The [checker](offset.py) enumerates every possible word through length five. Only the two words above decide the order. For each restricted reader continue until the two sets and next directions repeat. There are 28 reachable combinations for 19 alone, 28 for 40 alone and four for the inequality bit. Neither set ever empties alone. This proves the ambiguity at every finite length for those readers. Other journal entries or known restrictions on the commands could distinguish more.

On the [previous sweep](books.json.gz), hide the starting index and use the final 74 readings of each opening. Eight of 80 openings at each priority force the order after 16, 23, 24, 35, 38, 39, 54 or 68 readings. Both orders still fit the remaining 72 excerpts. The new experiment identifies a feature of the applied drive on selected records. The 64-turn spacing, common window registration and allowed operations are still given. The result supplies no independent physical duration or excitation energy.

Run `python3 -IBS offset.py` here or `python3 -IB offset.py --native` to check both service traversals and all eight signed books.
