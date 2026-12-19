# Which return can carry an independently varied setting?

**Each ordinary Thread sphere has one unambiguous example in the
first 22 active writes.** On the first sphere the vacancy travels
from home 10 via 13 to 15 and back. It remains at 15 for an entire
write. Its hand reaches 10 before cancellation. A sharp read at 10
can therefore test whether the hand encountered the remote
settings. The detector test is [separate](../turnaround/README.md).

[Selection](PLAN.md) · [Reader](read.py) · [Both histories](rows.json)
· [Independent comparison](test_paths.py) · [Settlements](../REPLAY.md)

## 1 · Which discrepancies return?

Both spheres have 1,280 homes. Run to full consent and seal. The
22-write window is the earlier [numerical comparison](../RESULTS.md)
window. It restricts the readout only. The route search uses
matchable incoming and outgoing words at both ends of each contact.
No opening value or hand outcome is passed to the search. These
histories were already used to study signs. We chose the settings
after looking at routes. This is a retrospective test.

| L3 start | 1503001 | 1513001 |
|---|---:|---:|
| Active writes to consent | 272 | 4,518 |
| Opening discrepancies | 364 | 377 |
| First releases by 22 | 314 | 314 |
| Of those, with a like meeting | 133 | 132 |
| Still awaiting release at 22 | 50 | 63 |
| Final excursions back to release site | 26 | 25 |
| Of those, with a like meeting | 15 | 13 |
| Excursions with a complete stationary write elsewhere | 5 | 4 |
| Of those, with a like meeting | 4 | 3 |
| Unambiguous return and cancellation at sender | 1 | 1 |

One row of the [export](rows.json) follows one opening discrepancy.
A transfer on an odd total exchanges hands. The hands stay at
their addresses on cancellation. A now neutral hand can still
cross before the write closes. Such a hand returning to the
sender after cancellation elsewhere fails the selection. A
like-charge meeting leaves the hand routing defined in the
algorithm. Loads alone might not distinguish the carriers there.

For every release choose the last earlier close at the release
site A, requiring at least one intervening close away. An
excursion qualifying for the reply comparison also has to
include a full write with no hand exchange at a remote B.
If there are several stays choose the longest consecutive run,
earliest in a tie. Require cancellation at A and no like meeting
on the whole route. The [independent test](test_paths.py)
simultaneously permutes all hands by contact layers to check
the individual slot traversal, including all the exclusions.

## 2a · Which readings are the markers?

A marker is the magnitude of the difference between two recorded
opening offers at a known edge and write. Keep the winner fixed.
A candidate marker must come after write 1, whose differences
initialize the links. At B exclude contacts incident on A so A's
own local openings do not already contain the remote marker.
Both examples below have an independent release instrument at A.
Whether its one binary outcome discriminates the predicted
responses requires the separate sign test.

* **1503001.** The vacancy from 13 reaches A = 10 at close 1.
  Its launch marker is edge 626 on write 2. It goes through 13
  to B = 15 on that write. While holding on write 3, it contacts
  13, 14 and 12 there on edges 1688, 1686 and 1687. These are the
  reply markers. On write 4 it retraces the two transfers via 13,
  meets a double at edge 1170 between 10 and 11 and releases at 10.
* **1513001.** A = 1199 sends the opening vacancy to B = 1197 at
  write 1. There is no independently varied launch marker in this
  comparison. B keeps the vacancy through writes 2, 3 and 4.
  Edges 938 and 939 at B supply six reply markers. The shared
  edge 1798 is excluded. Write 5 carries the vacancy through
  1189 to 1210. The next two writes go to 1211 and back to 1210.
  Write 8 returns through 1189 and 1197 to 1199 and cancels at
  edge 1795 with 1196. The release occurs at 1199.

## 2b · How much waiting is timed?

Each home uses the reference interval $\pi/(6\log 3)$ per active
write. The four event labels below come from the indicated
origins. They are labels of writes containing the transfers.
The last column counts **whole** stationary writes bracketed by
the arrival and departure writes at B.

| Start | A sends | B receives | B sends | A receives and reads | Full B holds |
|---|---:|---:|---:|---:|---:|
| 1503001 | 2 | 2 | 4 | 4 | 1 |
| 1513001 | 1 | 1 | 5 | 8 | 3 |

No sub-write duration is available. Equal labels on departure
and arrival do not imply zero travel time. Even at equal rates,
subtracting the two label differences omits unknown fractions
of both writes. The recorded settings are fresh local draws.
No remote observer has been shown to decode a request before
choosing a reply. A route and a measured stationary interval
do not fix a physical distance or signal speed.

For each history we rechecked the two endpoints' actual
deliveries and those at 0 and 1279. They agree on the full
active commitment and on every selected path. These are four
readers of the same history, counted once.

| Start | A last receipt and seal | B last receipt and seal | Seal at 0 | Seal at 1279 |
|---|---|---|---:|---:|
| 1503001 | 314, 315 | 316, 317 | 320 | 316 |
| 1513001 | 4,562, 4,563 | 4,561, 4,562 | 4,566 | 4,562 |

## Reproduce from the repository root

The [first manifest](../phase/manifest.json) has SHA-256
`714ea93a2db0c634e094a4f63755c858c98cccd6345f6371693028b787afee9f`.
The [second manifest](../confirm_view/manifest.json) has SHA-256
`b9349e5d8fc15499c1756bf5178bc742c0ba2f379c0563e6ea096e73d0474490`.
Use [the complete confirmation run](../REPLAY.md) to reproduce
the seals. The compact view suffices for the independent path
tests.

~~~sh
p=model.candidate_laws.unison_thread.natural_return
d=model/candidate_laws/unison_thread/natural_return
python -m pytest -q "$d"
python -m "$p.read" ../runs/thread-L3-1513001/confirm | cmp - "$d/rows.json"
~~~

The export is keyed by panel. In each row `origin` is the opening
address, `q` the opening load minus one, `j` the detector A,
`t` the release write and `b` the selected B when present.
`closes` starts at opening 0. Each `events` entry gives the
one-based write, edge, hand's incoming home, other home, the two
zero-based slots and the two contact words. A word encodes four
ternary digits from high to low, giving the local and partner
loads before and after the comparison. `launch` and `reply`
contain write and edge pairs. `eligible` indicates a selected
remote hold. `all_reply` includes the contacts shared with A.
