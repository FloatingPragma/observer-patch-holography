# Two half turns on one release

**2a and 2b · Level-indexed repair v0.1 · complete Level 4.** Observers 1982 and 1928 find the same joint distribution of their whole books with zero, one or two half turns. Observer 2494 can tell the preparations apart. The second turn acts on the payments from the first. It restores all four final books on each input. An intermediate observer can still tell whether the first turn happened.

| Commands | 1982 and 1928 receive equal masks | 2494 receives mask 7 | Four final books on input 1, hexadecimal |
|---|---:|---:|---|
| Straight, straight | 1/3 | 1/3 | `3c 1d 1c 3d` |
| Turn, straight | 1/3 | 3/3 | `1c 3d 3c 1d` |
| Turn, turn | 1/3 | 1/3 | `3c 1d 1c 3d` |

The columns count inputs **1, 2, 7** once each. Every final observer receives just one payment through settlement. Read them in order 1982, 1928, 2494, 2440. Discard the low three door bits to read the mask. The first two observers see each of (7,3), (3,7), (7,7) once. Even their equality answer on each matched input stays fixed. Their local pair pages and registered marks add no distinction. The census is supplied. The table gives exact counts on these three openings.

## What the turn does

Use the [measured split code](../DETECTOR.md) and the [quarter turn](../../../../choice/trine/quarter/README.md). A split is $v=a+2b+4c$. Give a fourth wire the bit $d=1-c$ on the moving cycle $1,5,6,2$, and set all four bits to one at the stopped code 7. A quarter step on these five inputs is the permutation $(a,b,c,d)\mapsto(d,c,a,b)$. Its square exchanges **both pairs**. This predicts how a half turn must act on each incoming code. The [paired-date calibration](../../../../../../../../../../../../../openRSI/measurement/clock/RECIPROCITY.md) supplies no weights here.

Write the four bits **once** at 1873, 1960, 2385, 2472 with mask 3 for zero and 7 for one. Every other station starts unmarked. A laboratory controller chooses when each eligible sender may pay. For each pair the two senders each pay towards both outputs. The first relay on each route starts with two units and sends one payment. It sends a blank if allowed to pay before its input arrives, and the live mask if allowed to pay afterwards. Pass the straight routes late for a straight command, the crossed routes late for a turn. Each output therefore collects one blank and one live mask. It transmits their union. Every relay keeps its records.

The first stage sends payments through 2007, 1977, 2519, 2489. Read their first receipts to test its action. Their deliveries feed a second set of relays on the **same release**. Neither stage reads the bits to choose a route. Separate command words use fresh openings. The controller supplies the opening, hands and local service permissions. The [native service](../../../../../../../../../../../../../engine.py) makes every payment and runs freely to settlement after the 70 controlled transfers. Each layout uses 82 initial units, zero further grants, zero withdrawals and 192 payments including the controlled prefix. Counts on every directed contact agree across all inputs and commands within each layout. The relative order of issues and receipts at the first relays changes.

## Two ways to catch an incorrect interpretation

1. **Repeatability alone misses a wrong turn.** Exchange only the first pair. On the four moving inputs this also restores every final book after two calls. After one call 1982 and 1928 agree exactly with a full turn, but 2494 and 2440 both disagree. On the stopped input neither operation changes the bits.
2. **Keep the later receipts.** In our first layout the final readers were 1940, 2004, 2452, 2516. Their first receipts also return. On input 1 the first two entries at 2004 are `1d 3c` after two straight calls and `1d 1c` after two turns. The second payment, from 2011 on the first link between stages, reveals the intermediate result on all four moving inputs. We chose the layout in the table after seeing this effect. Even there, observer 2007 retains the intermediate answer on its first receipt.

This is a reversible operation on the delivered **code**. A classical permutation explains the contrast. If the entire ordered list of contacts at every station were also fixed, the same initial masks would give identical payloads. Follow matched issues and receipts in causal order and apply the union rule at each receipt. The observed change requires a difference somewhere in those orders here. The experiment neither transports F’s measured history to this apparatus nor establishes a coherent quantum phase, an autonomous rotation or an elapsed time.

Run `python3 -IB check.py` here with NumPy and a C compiler. The [replay](check.py) checks both layouts, five inputs, six command words and both traversal orders of the free service. It verifies the full payment tape digests and prints the illustrated records.
