# Which of the five work buyers can time a round trip?

Three pairs on the source-treated Level 202 opening completed an ordinary one-grant round trip from **both** ends: 1 and 2, 1 and 4, and 1 and 6. Three more pairs gave a return in one direction. On the blank opening the only return was from 0 through 2 and back to 0. Observer 2 could mark that return at its first actual receipt. Observer 0 then recognized the answer in its own journal.

### Ten launches on the same priced openings

Each member of the five-station survey releases one grant from the cleared opening. No further funding enters these first trials. Every working issue is paired with its receipt. When a flight from A visits B and later returns to A, the next payment at B follows its receipt with **zero intervening credits**. This gives a local event order, while a sub-credit handling time remains possible. Each reported time below counts incoming credits at A from the **original launch** to that answer, including earlier visits back to A. The two source-treated columns give credits at A and at B from two separate launches. A dash means that the registered release from that end supplied no complete return through the other station before clearance.

| Pair A, B | Blank, from A / from B | Treated, from A / from B | Treated squared work range at a 96-grant bid |
|---|---:|---:|---:|
| 0, 1 | — / — | — / — | 203/144 |
| 0, 2 | 5 / — | — / — | 133/96 |
| 0, 4 | — / — | — / — | 3/2 |
| 0, 6 | — / — | — / — | 11/8 |
| 1, 2 | — / — | 2 / 1 | 65/96 |
| 1, 4 | — / — | 3 / 1 | 2/3 |
| 1, 6 | — / — | 1 / 1 | 97/144 |
| 2, 4 | — / — | — / 1 | 287/288 |
| 2, 6 | — / — | 1 / — | 305/288 |
| 4, 6 | — / — | 1 / — | 95/96 |

For example, on the treated opening, launcher 1 visits 6 and returns, then visits 2 and returns, then visits 4 and returns. It sees one new credit on each excursion. Its accumulated launch-to-return counts of 1, 2 and 3 reflect that itinerary. On every successful trial, the time from A's **last departure before B's first visit** to the next return was one A credit. With only a single mobile grant, A receives no intervening payment while the unit is away. Unequal paid ranges can therefore give the same one-credit count on this instrument. The ten independent 96-grant range purchases include both stations’ debits, and the reader also checks the 24-grant ranges. [Work ruler](../README.md) · [Complete local books](books.json.gz)

### A receiver-triggered answer on the blank opening

The first positive pair by the registered selection rule was A = 0 and B = 2. Observer 0 had four earlier receipts when it last paid 7. The probe then followed **0→7→18→9→2**. At 2's first receipt, a fresh reply marker could be attached to its next issue. The answer travelled **2→9→18→7→0**. Both parts were four actual transfers, with the turning event at transfer 42 from the original launch and the marked answer at transfer 46. Observer 0 received the answer from 7 on **its fifth credit**. Observer 2's receipt and following issue were both at its credit 1.

Allow two extra grants at that same receipt. Observer 2 now issues three marked payments instead of one, and other observers record the extra branches. The same first issue reaches observer 0 through the same three intermediaries. Every entry in 0's marked journal, including its fifth-credit answer, agrees exactly between the one- and three-issue preparations. Unmarked shams retain the ordinary contact sequences at both funding levels. Thus 0 can identify a causally triggered answer, but this comparison lets it read neither the extra response work at 2 nor an elapsed time shorter than one credit. On this same blank opening the squared 0–2 work ranges were 5/4 at 24 grants and 65/48 at 96.

The full work price matrix still has only partial echo coverage. Even on the reciprocal pairs, a conversion to physical radar range requires a calibrated elapsed time for the local excursion, a turnaround correction and a propagation standard. The raw one-credit readings alone do not supply those premises. This test establishes finite round trips for the named observers on one bounded Level 202 opening with seed 1477. It assigns no global clock or universal range.

Run `python3 -IBS read.py` to check the table, all ticket pairings, the actual marked ancestry and the cross-matched work prices. Run `python -IB acquire.py` in the native simulation environment to repeat the releases, marker and funding controls under both service orders. [Registration](PLAN.md) · [Acquisition](acquire.py) · [Receipt reader](read.py)

**A check independent of clock spacing.** In the treated flight from 1, the first return via 6 strictly precedes the first return via 4 in the same notebook, starting from the same launch. Yet 4 is closer to 1 on both purchased rulers and on the [limiting ruler](../limit/README.md). The finite bound proves this range ordering on either opening for every budget of at least 2,850. Any increasing dating of 1's events preserves the reverse ordering of the two returns. Thus one increasing conversion of elapsed time since the original launch cannot give the two direct work separations. A survey based on separate prompt signals would have to account for the earlier excursions and compare the actual responder waits. This is a follow-up comparison on the registered books.
