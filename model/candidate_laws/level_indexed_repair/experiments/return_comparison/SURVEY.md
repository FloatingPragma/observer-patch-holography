# Do the clocks appear with unaligned hands?

**No complete circulation passed this test on the six surveyed
openings.** Individual observers can still predict some later
payments. These tests concern the specific [circuit](README.md)
on level-indexed repair v0.1. The final law remains open.

## 1 · Screen and match

Use placement 1 and seed 1477 with the original five marks and
receiver priority. Keep the random hands. Compare the standard four
units per station with three per even station and one per odd station.
Use the mechanical entries only. Scan every station from opening to
settlement, allowing any start. Require eight successive repeats of
the same rotation of 312 or 321 with six receipts per repeat.
[Plan](JOINT.md) · [Scan](survey.py) · [All candidates](survey.json)

| Level | Opening | Stations | Local 312 | Local 321 | Same-order rings |
| --- | --- | ---: | ---: | ---: | ---: |
| 3 | Four | 2,550 | 10 | 3 | 0 |
| 3 | Three and one | 2,550 | 97 | 104 | 1 |
| 4 | Four | 10,200 | 32 | 49 | 0 |
| 4 | Three and one | 10,200 | 533 | 477 | 1 |
| 202 bounded | Four | 6,426 | 1 | 1 | 0 |
| 202 bounded | Three and one | 6,426 | 179 | 188 | 1 |

The columns can overlap in one book. A ring requires six qualifying
neighbours. In each survivor follow the [specified issue](MATCH.md)
from a triple of payments into the next triple, using payer, payee
and directed ordinal. Try all starting triples and both directions.
For the surveyed sign the longest chain in each ring has just two
triples. A complete circuit requires at least six. The prepared
controls give at least 56. [Bilateral check](match.py) ·
[All three rings and their neighbours](rings.json.gz)

## 2a and 2b · A weaker question about their records

Can a group predict the next interval from two identical intervals?
The [second test](TRANSFER.md) uses the already selected sites and
signs. A qualifying block has twelve mechanical entries with two
issues and two receipts per contact in the selected burst order.
At each local cut require two identical qualifying blocks. Along
every shared edge the issued and received ticket counts must match
in each direction. This enforces the same match two blocks earlier
because exactly four went in each direction during training.

Predict the next twelve entries at each station. Separately predict
the incoming count from each enrolled neighbour's next twelve
entries and check the counts both ways. A mismatch on any enrolled
contact fails that count comparison. This second check uses the
neighbour's later book. Counts can match even when the order differs.

| Seed 1477, three and one | Enrolled six-site cuts | All next blocks exact | Internal counts match |
| --- | ---: | ---: | ---: |
| 3 | 6,618 | 5,602 | 6,109 |
| 4 | 0 | 0 | 0 |
| 202 bounded | 6,901 | 5,746 | 6,568 |

For example, the Level 3 registers 65, 70, 67, 292, 295 and 288
have completed 27, 26, 27, 28, 33 and 32 entries at a matching
cut. Each correctly predicts its next twelve entries. These are
local indices. The data do not establish simultaneity or equal
physical durations. Many cuts overlap.

## Fresh seed

With seed 1478 no six-site cut enrolled at the same sites in
either opening. The [fresh books](fresh.json.gz) also test each
adjacent pair on its own. The table covers all eligible cuts
on the six pairs at each level.

| Level | Opening | Pair cuts | Both next blocks exact | Both counts match |
| --- | --- | ---: | ---: | ---: |
| 3 | Four | 7 | 0 | 7 |
| 3 | Three and one | 488 | 259 | 452 |
| 4 | Four | 42 | 6 | 34 |
| 4 | Three and one | 743 | 664 | 726 |
| 202 bounded | Four | 176 | 88 | 167 |
| 202 bounded | Three and one | 45 | 0 | 39 |

The two identical intervals can be followed by different readings.
The [exhaustive reader](transfer.py) retains these failures.
Neither a portable material clock nor a law-wide impossibility
follows from these finite comparisons.
