# How much history lets 38 name every future payment below 33?

**2a and 2b · [Release and separation](../README.md) · [Signed books](../doors.gz) · [Replay](sharp.py).** Fix the registered thirteen-worker layout. Withhold all phases, give 38 the door orders, and keep the single cleared trips. At a receipt from 33, **58 previous gaps** between such receipts suffice to predict the entire path of every later call to 33. At 57 gaps even the very next call can visit different workers. The forecast includes every numbered issue below 33 until each call returns to 38 or ends at a collector. It is conditional on further calls.

At any call, read a one if the next receipt at 38 comes from 33, zero otherwise. These readings are three local receipts apart. **131 completed bits** suffice for every next call. At 130 even the next path is ambiguous. Equivalently, ending at the first receipt after a call and including it, 391 successive receipts cover all 131 bits. Two actual intervals of 390 receipts in the extended book have identical local records including intervening issues, yet give different next paths.

## Why these lengths are sharp

At a reply to 38, enumerate the [legal last doors](../THEOREM.md) below 33 with 33 pointing to 38. Trace each next turn. Every loss needs another call from 38. The turn ends on the next success. Keep the list of ordered paths, each a list of worker and door pairs. Its length is the gap at 38 divided by three. Splitting a turn at its calls gives the bit sequence.

The replay checks the transitions are permutations. The extended layout gives one cycle of 1,128 turns or 2,521 calls. Each of the 1,128 earlier words of 58 gaps is different. Likewise each of the 2,521 words of 131 bits is different. This fixes every future path. Shortening either key by one gives equal histories with different next sender lists. Both failures occur even with the extra intervening symbols on 38's actual book. Number receipts from 33 starting at one. At 394 and 1,986 the preceding 57 gaps agree. At 2,368 and 576 the last 390 receipts agree. For the first member of each pair, the next call visits 33, 0, 33, 96 and 33, returning to 38. For the second, 96 pays the collector.

## Removing 1

Each of six cycles now has 72 turns or 161 calls. At 129, both children are leaves. Swapping which answers on each of its turns can preserve the total number of replies. The complete periodic past gives only **288** distinct gap histories among 432 phases. There are 144 singletons and 144 pairs. Even infinite history leaves some different next paths. The analogous 966 call phases give 322 singletons and 322 pairs.

One bit from 129 resolves every pair. At the marker take the last three completed turns at 129, bounded by four payments to 96. Each leaf has answered once. Did 64 answer before 134? With this bit, **23 past gaps** or **52 past call bits** suffice and one fewer of either can fail. These lengths are also sharp for recovering all distinctions visible to 38 alone. Dating the bit against 38's marker uses the matched books. No delivery of that bit to 38 is assumed.

If even the layout is withheld, 66 gaps or 149 call bits distinguish the two layouts in every phase, with overlap one shorter. This leaves the paired ambiguity in the reduced layout.

## Direct check

Start at receipt 301 from 33 at 38. Decode there once, using only earlier gaps and the marker, adding the single comparison at 129 on the reduced run. Hold out the next 10,152 turns at 33. The two receipt priorities agree.

| Layout | Calls | Numbered issues below and including 33 | Returns from 1 |
|---|---:|---:|---:|
| Extended | 22,689 | 67,068 | 216 |
| Reduced | 22,701 | 65,988 | 0 |

The replay scores the paths by matching the actual sender and outgoing door on every visited worker. Each prediction agrees. In the extended run it also checks a fresh prediction after every call and every return. Run `python3 -IBS sharp.py`.

## A second reconstruction without enumerating phases

The [direct reader](recover.py) starts at receipt 301 from 33 on the extended release. Take 141 successive gaps divided by three. Each is $3-x-y$ with $x$ the reply indicator from 96 and $y$ that from 0. The latter repeats every eight turns. In each residue modulo eight the measured gaps take both values 1 and 2, or both 2 and 3. In the first case $y=1$, in the second $y=0$. Subtract to obtain $x$. This recovers one whole period of the long branch and the phase of the short one.

Descend each recovered word from one successful call to the next. Each separation is again three less the child replies in that turn. At 129 split using the period three of 134. At workers with only one active child the separation directly supplies that child's bit. Restore the door order, ending a call at each failed child and at the final payment back to the parent. Rotate to the starting call by the position of the preceding success in the periodic word. The reader checks every inferred periodicity and call ending. It verifies **66,136** numbered issues on 22,374 subsequent calls after the 141 training gaps, including 213 replies from 1. This is a longer constructive route to part of the same test. The 58-gap forecast above uses the known recurrent phase table.

[Two counts and a single gap](CUT.md) test a change of layout. A repeated pattern can restore the same next action while both observers keep every earlier payment in their books.
