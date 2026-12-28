# A paid answer from 19 completes the central source reading

Observer 0 can tell all four source placements apart on opening 1501.
It combines the first 130 door entries of its own query with one
positive incoming symbol from home 19. It always decodes at its
**160th query entry**, absolute entry 3994 and credit 1979 on all four
placements. The original query uses a single batch of 32 grants at
home 0. The ordinary traffic carries the reply without further funding.
[Frozen instrument and stop](PLAN.md) · [Dated transfers](receipts.json)

**2a · What the homes read.** The two switches move grants between the
two pairs of outer funding homes. Observer 0's own unmarked book
distinguishes 0, 4, and the pair 8/12 by entry 130. Even its complete
unmarked book is identical on 8 and 12 for every tested dose. At its
30th new entry, home 19 pays through outgoing door 2 on placement 8
and receives on incoming slot 2 (opcode 5) on placement 12. Both are
positive actions. Its reporter sets code 1 for the first, 2 for the
second, and 3 for an unrecognized opcode. It reads no source labels,
old entries, or later arrivals.

| Actual placement | 0's unmarked 130-entry class | Symbol received at 0 | Arrival, query entry | Arrival, credit | Frozen answer |
|---|---|---:|---:|---:|---:|
| 0 | 0 | 1 | 129 | 1964 | 0 |
| 4 | 4 | 1 | 129 | 1964 | 4 |
| 8 | 8 or 12 | 1 | 137 | 1968 | 8 |
| 12 | 8 or 12 | 2 | 135 | 1967 | 12 |

**2b · How 0 receives the answer.** The instrument arms at the first
committed service boundary after the registered local entry at 19.
Two reserved label bits carry the symbol on subsequent payments. All
working issues are matched to their receiving journals. From 0's first
positive receipt the decoder traces the paid tickets back to 19,
checking each intermediate payer had already received the same symbol
on its own clock. The receipt records both endpoints' entry and credit
at every hop. Every home's issue and receipt sequence and its three
unreserved payload bits match the original query on all arms.

Disabling the reporter removes the code and leaves all four 1501 arms
without an answer under the registered rule. Swapping the two symbols
on placements 8 and 12 reverses their decoded answers. Their unmarked
books still match exactly. The decoder takes its inputs only from the
first 160 entries at home 0. The source placement is used to calibrate
the lookup on 1501 and to score a frozen prediction afterward.

On openings 1499 and 1500, observer 0 reaches the stop and receives a
positive code on **all eight** held trials. None of those trials has
a previously calibrated 130-entry central prefix, and all eight
return “unknown”. Thus the paid channel transfers on these openings;
the four-way source calibration is established on 1501 alone. This
identifies a preparation by an observer measurement and supplies no
shear angle or proper distance. [Parent query and outer-source criterion](../README.md)

Run `python3 -I -S -B readback.py` here with Python 3.10 or later.
With NumPy and a C compiler, `python3 -I -B send.py` recreates all
18 native trials. [Native acquisition](send.py) · [Finite decoder](readback.py) ·
[Paid journals](native.json.gz)
