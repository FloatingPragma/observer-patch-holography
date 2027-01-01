# Can one observer distinguish a quarter turn from a mixture?

[A single receipt at the final outlet distinguishes a change at one gate](terminal/README.md)

[How much can one observer retain of both answers?](joint_answers/README.md) A delayed choice based on an original page attains the exact joint limit on the extended panel.

**2a and 2b · Yes, on a controlled source.** Observer 1028 on a complete Level 4 sphere and observer 32674306 on each of two bounded Level 202 collars can tell the difference on their **third receipt**. The two endpoint preparations L and R and the intermediate preparation M have exactly the same positive Z fraction. The earlier measurements give identical statistics for M and an equal mixture of L and R. The new measurement separates them.

| Fraction of positive readings | L | M | R | Equal mixture of L and R |
|---|---:|---:|---:|---:|
| Z | 1/4 | 1/4 | 1/4 | 1/4 |
| L | 1 | 5/8 | 1/4 | 5/8 |
| R | 1/4 | 5/8 | 1 | 5/8 |
| M | 5/8 | **1** | 5/8 | **5/8** |
| N | 5/8 | 1/4 | 5/8 | 5/8 |

Each entry is a separate detector choice. A single M reading can be ambiguous. In the 32-ticket census M gives **32** positive answers for the intermediate preparation against **20** per 32 for the mixture. Both use the same contacts and clock. No signal reaches the observer before release.

## An example from the receiver

In the [books](books.json.gz) for Level 202 take split instruction 1 and initial signs 4. At setting M the two gate orders give the following hexadecimal entries.

| Local event at 32674306 | Straight | Turned |
|---|---|---|
| First receipt | 1c | 1c |
| Second receipt | 1b | 1b |
| Payment | 18 | 18 |
| Third receipt | 3d | 2d |
| Payment | 39 | 39 |

Ignore the three low bits identifying the door. Read an incoming mask 3 or 5 as positive, 7 as negative. Multiply the three signs. The observer gets minus in the first experiment and plus in the second. For Z both orders deliver the first column exactly. The [reader](read.py) checks that every matched Z book is unchanged, and that the records at M up to the third arrival are identical before the arrival itself.

## How the choice is made

The [earlier apparatus](../README.md) used two facing pairs. Here a third pair has the same writers, relays and gate. All three have new positions to permit [delivery to one observer](layout.py). Both members start with masks containing two labels. The two signs within a pair either match or differ. Call the latter a split. Three bits a,b,c record the splits in the three pairs. The encoding is a + 2b + 4c.

1. Writers load the first signs and the two alternative instructions at each pair with 18 directed payments. A and B in the earlier apparatus now correspond to bits b and a. For the Z and L preparations use the earlier split choices. If a and b differ, count both choices of c equally. Otherwise take c = 1. Count all four orientations of the individual first signs compatible with the required product. For Z that product is positive. For L flip it exactly when a = 1.
2. Choose which relay pays first in all three groups, using the same 15 directed payments in either case. The second sign of each pair uses either the original split or the corresponding bit of **(a XOR b XOR c, c, a)**. This map was chosen to put the third instruction into the second pair and to exchange the first two splits after two applications. On the five allowed split patterns these demands fix the permutation uniquely. With only the three earlier patterns a permutation squaring to the single exchange is impossible. [Enumeration](check.py)
3. Choose a detector by granting two units to one member of each pair. The setting number has the same bit order. A one asks for the second member. Release ordinary service. The routes in each group join before reaching the observer, with three distinct incoming branches. Their masks arrive unaltered. The observer’s first two outgoing payments return to earlier senders and then to empty neighbours. No further intervention is needed.

The five settings Z,L,R,M,N have numbers 0,1,2,4,7. The other three settings are included in the replay. The turned instructions act on the enrolled preparations in the cycle L → M → R → N → L. Each arrow is tested on a fresh prepared source. Both instructions are preloaded. The experiments establish the action on the measured table. They do not show repeated free evolution of one delivered signal.

## What the experiment establishes

The [finite argument](PROOF.md) uses a further preparation to test whether two ordinary real planes can explain these counts. If a positive matrix description uses one density matrix for experimentally indistinguishable mixtures, the three directions must anticommute in pairs. The switch then acts as a quarter turn of the relative phase. Without that premise, the classical instructions above also reproduce every answer.

The preparation weights, including those of the additional test, are supplied. Retaining only c = 0 when the first two splits differ preserves all four earlier readings on L, but the M reading on L changes from 5/8 to 1/2. Even on the same hardware the full set of possible source selections violates the proposed matrix description. Its validity concerns the specified preparations and their mixtures. [Clock comparison](CLOCK.md)

## Can the switch be moved or priced?

With [additional pairs written in advance](turns/README.md) the experimenter can now choose a turn **after** writing and still test the same eight questions. Alternating four paid calls gives the complete cycle. An extra question and a reversed order reveal the retained instructions.

With a fixed detector and a [gate after settlement](completed/README.md), the best average accuracy on the five sharp questions is 33/40. The preparation switch reaches 40/40. At the [final outlet](work/README.md) opposite signs can fund identical paid jobs. The deposit price cannot measure a nonzero gap between the two poles.

## Replay

Run `python3 -IBS check.py` here. The [checker](check.py) verifies [the complete local histories](books.json.gz) and the counts at all settings for every preparation. Run `python3 -IBS read.py` for the payment audit alone. With the reference dependencies run `python3 -IB acquire.py` for the [native acquisition](acquire.py). Two native runs agreed byte for byte after decompression.

Each mount uses one opening and all 8 split patterns, 8 initial sign assignments, 2 gate orders and 8 choices of detector. The 3,072 trials include controls. Enrollments and repeated weights reuse these records. Their fractions carry no sampling error on this census. The two collars repeat the same experiment.
