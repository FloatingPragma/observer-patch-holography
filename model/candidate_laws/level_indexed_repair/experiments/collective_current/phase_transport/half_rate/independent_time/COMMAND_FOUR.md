# Four commands test the prediction of 11/32

**2a · Level-indexed repair v0.1, bounded Level 202, panel `202/0/0`.** In **22 of 64** fresh native runs C read one on the square at both ends. This is exactly $11/32$, the [prediction from the shorter runs](COMMAND_TRANSFER.md#what-if-c-keeps-every-other-reading). The prediction preceded acquisition in this workspace. It was not separately preregistered in public.

[All records](command_four.json.gz) · [Acquisition and reader](command_four.py) · [Permissions](../../../../../openRSI/commands/MIX.md) · [Clock reading](../../../../../openRSI/commands/MARKS.md)

## What the observers checked

Use openings 54, 3, 14 and 1, ordinary receiver priority and the first bounded placement. Run every four-letter word in J and G on each opening. Both commands restrict the same two buyers and differ in their immediate replies. Each path continues without a reset. All 64 paths completed. The laboratory supplies these permissions and gives each path equal weight. The fractions are an enumeration.

Observer C (65183) counts receipts from B (65176). At receipts $k=2$ through $6$ let $x_k$ say whether C has paid B at least $k$ times. From the delivered credit $m_k$ of V (65166) read $y_k=3k-2-x_2-m_k$. Take $X_k=(1-2x_k)y_k$, so $X_k^2=y_k$. The reader gets neither the opening nor the commands.

| Mean product with the initial reading | 0 intervals | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| Sign $X$ | 1/2 | 1/4 | 1/8 | 1/16 | 1/32 |
| Square $X^2$ | 1/2 | 1/4 | 3/8 | 5/16 | **11/32** |

C has all five readings at the ordinary stop. U (65180) independently checks for a payment from C in each intake containing its sixth payment from P (65157) or S (65171). The stop covers only P. A copy that continues for two more ordinary half-services covers S as well. U's answers are $(1-x_6,1-y_6)$ on all 64 copies. The checker also compares all 256 command blocks and immediate replies with earlier controls and verifies the seven final purchase records per run.

## What the longer spacing preserves

The full five-point records have the same counts under reversal. The two overlapping four-point distributions agree. At receipts 2, 4 and 6 the **entire triple distribution** agrees with the earlier two-command transition applied twice. The pair 00 stays fixed. Among 01, 10 and 11 each pair remains with probability 1/2 and moves to each other pair with probability 1/4. The square's Hankel determinant at this spacing is $C_0 C_4-C_2^2=1/32$.

This gives a finite diffusion description when C keeps every second reading. At the intervening spacing $C_2>C_1$ for the square, which excludes a nonnegative self-adjoint contraction there. The measured decay depends on the supplied command distribution. It gives no frequency or energy of a freely released excitation. The four-command test covers this one placement and priority.

Run `python3 -IBS command_four.py` here. With the simulator dependencies, `python3 -IB command_four.py --native` repeats the native acquisition and compares the complete decompressed records.
