# Keeping the emitter identity reveals a persistent incidence change

On the driven near screen, detector …788146 can continue distinguishing the two-unit preparation **after both local work prices have become equal**. The distinction requires the emitter’s identity. In each 144-shot cycle, detector port 0 gains five arrivals from A (…788051) and loses five from B (…788058). Its total is 16 clicks in each preparation. All seven screen observers also agree on the same total at every receiving door over that cycle. [Original bid and aggregate-count experiment](../README.md) · [Registered prediction](PLAN.md) · [Complete signed acquisitions](books.json.gz)

R and V each hold one extra unit in the early preparation. The blank preparation starts them empty. A and B take turns releasing a single grant, with the next shot admitted after the prior one clears. Each payment on a flight has a signed issue and matching receipt. This lets the observers associate a detection with the issuing observer. No new bit is put into the probe. During the repeating cycles every shot reaches the near screen.

| Recurring release order | First repeating prefix | Cycle length | A hits on …788146 port 0, early / blank | B hits, early / blank |
|---|---:|---:|---:|---:|
| A B A B A A, the archived order | 8 | 144 | 9 / 4 of 96 | 7 / 12 of 48 |
| A A A A B B, same six grants reordered | 9 | 144 | 6 / 8 of 96 | 10 / 8 of 48 |
| A B, equal alternation | 9 | 816 | 32 / 32 of 408 | 72 / 72 of 408 |

For the archived order the two conditional probability differences at this port are **+5/96 and −5/48**. Across all ports the total-variation differences within the A and B samples are **7/96** and **7/48**. Grouping the same grants reverses the sign at this port; the total counts in each arm are identical between those two schedules at **every six-shot prefix through 300**. Literal A/B alternation gives zero lasting change at every port for each emitter. This result concerns the listed schedules; arbitrary random arrival programs require a separate comparison.

## Why these counts repeat

The seven interior homes each pay their registered doors cyclically. For a single cleared release the next route is determined by the emitter, the next door at each home, and which homes are still empty. On receiving the grant an empty home retains it. A filled home issues to its next door and advances that door by one. First arrival at the screen ends the flight. The ticket's payload can change independently of this route.

The [reader](read.py) initializes each next door from the last **signed issue in that home's preparation history**. It checks every subsequent signed issue, receipt, arrival door, interior absorption, source bid and reported detector against that single-grant update. It then compares the two lists of door positions, two sets of empty homes and next emitter at successive clearing points. All five entries repeat at the prefixes in the table. Determinism gives every subsequent emitter and port reading by induction. The archived order reproduces the original 96 acquisitions exactly. Fresh native acquisitions cover 300 shots per arm for each four-to-two schedule and 828 per arm for equal alternation, on both collar widths 14 and 18.

The finite **M/N** bound applies to the histogram obtained by dropping the emitter identity. At every clearing prefix the reader verifies that all aggregate door changes are nonnegative and their sum is at most two. Assigning those counts back to emitters is order-dependent, and the opposite changes cancel after summing. The experiment identifies a memory of preparation in the incidence of paid signals. A stationary gravitational mass, a bending angle and a galaxy-scale profile would each require a further observer comparison.

Run `python3 -IBS read.py` to verify the two archives and the recurrence. Run `python3 -IB acquire.py` in the simulator environment to reproduce every signed follow-up release.
