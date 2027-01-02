# When C can hear a difference that two isolated groups miss

**2a · OW-03/30 · 2 January 2027.** C tries to pay X. It can do so on one release and must refuse on the other. Before the groups exchange payments, **every fresh payment test on either group gives the same answer on both releases**, even if the two groups compare their new notebooks. One earlier entry at D explains the whole effect.

[Plan](PLAN.md) · [Run the experiment](acquire.py) · [Six releases and 54 tests](crossing.json.gz) · [Check the records and proof](read.py)

## What C does

Use the first bounded Level 202 placement with ordinary intake order and [both resting captures](../../../README.md). Supply six extra grants at 62094 or 65244 at release. On its own book U counts nine receipts from P. Let U pay S next. Immediately after that service, including credits delivered with it, suspend ordinary traffic. Each letter below asks one named station to make one payment if it can. Start each test from the same stop on a separate copy. The laboratory supplies the stop, copies, address list and request order. Request numbers count offers.

| Requests | Extra grants at 62094 | Extra grants at 65244 |
|---|---|---|
| C H H V Y Y D C | D pays 65173. C refuses. | D pays C. C pays X. |
| C H V H Y Y D C | D and the final C refuse. | D and the final C refuse. |
| H H V Y Y D | D pays 65173. | D pays C. |
| Give D one further grant and ask D alone | D pays 65173. | D pays C. |
| No stop, leave the release alone | U hears C with S, then P alone. | U hears C with S, then S with P. |

On both releases C first pays U and empties its account. H spends once outside the group and once on V. That lets V pay Y. Y spends once outside and once on D. D can now pay through its next door. Only one door funds C. Exchange the third and fourth offers and V has nothing when asked. On the successful order, **X receives a new ticket**. This survives in both endpoint books. In the [previous order control](../repeat/README.md) the same payments merely occupied different places in the request list.

Opening 54 was selected using existing free histories. The predictions transferred unchanged to 71 and 84, two openings already chosen for an earlier experiment. The three seven-station histories differ for each release site. The spendable counts and next doors repeat exactly, so those openings repeat one comparison. The acquisition independently reproduces the paid trap experiment for every opening and site. It checks all four preparations against the original price controls and matches all 166 free books of the double capture. The extra grants change the surroundings. The cost of the stop and probes is outside that price.

## Why the isolated groups agree

Give each group a fresh book. It can record every new issue, incoming payment, recipient and refusal, in order. It cannot read the earlier pages, absolute ticket numbers or preparation label. No fresh funding. On an isolated copy other stations can receive but cannot pay. Pool the new results of both groups on separate copies as often as desired, choosing later requests from earlier replies.

| Group | Station | Spendable at the stop | Next recipient |
|---|---|---:|---|
| Left | U 65180 | 0 | P 65157 |
| Left | X 65176 | 0 | C |
| Left | C 65183 | 1 | U |
| Left | H 65165 | 3 | 64786 |
| Right | V 65166 | 0 | Y |
| Right | Y 65163 | 1 | 65252 |
| Right | D 65178 | 0 | 65173 or C |

Six earlier books match byte for byte within each pair. D's last three payments are **65173, C, Y** versus **C, Y, 65173**. The same three recipients appear in a different cyclic order. All left answers agree by induction. On the right, Y's only possible payment goes outside. V and D stay silent. Pooling the replies thus preserves agreement for every adaptive test in this class. The [old questions](../RESULT.md) XXC, DD and DDCXDCD give identical replies too. D itself knows the difference if it keeps its old book. The grant control makes this memory audible to a neighbour.

For these seven stations a breadth-first search exhausts 160 reachable pairs of conditions. Among common fixed request sequences, the earliest recipient difference is at six, when C can already see a credit. The earliest difference in **whether a requested payment succeeds** is at eight. The search counts no outside response or added funding.

## A complete comparison at earlier stops

The [reference rule](../../../../../../../../../../RULE.md) gives a short proof. For any allowed group, spend until nobody there can pay. Record each initial spendable count and each worker's first recipient, leaving a blank for a worker that never paid. No competing legal sequence can make a first payment beyond the corresponding worker's final count in that run. At that first excess all incoming payments would still be prefixes of the finished lists and the worker would have exhausted its funding. Thus every blank stays silent for every schedule.

Equality of these summaries suffices by induction because a payment advances one door cyclically and credits one recipient. Conversely, asking a single station until it refuses recovers its initial spendable amount because no door returns to the sender itself. With these amounts matched, replay a complete drain. Any unequal active door reveals itself on the first differing recipient. This proves exact equivalence on the stated tests, including adaptive choices. The reader checks complete drains on both sides and on their union.

Take all 2,184 stops from [the earlier panel](../README.md), P5 through P10 on opening 54. Include all 24 stops on zero-grant controls. Compare the recorded intake cut with the cut one service later, checking that service against the books of the senders and recipients. The second cut is a comparison of local payment order. Some services make no entry at U.

| Stop | Distinct paired isolated answers | Distinct connected answers | Isolated classes that split | Stops in those classes |
|---|---:|---:|---:|---:|
| P intake | 54 | 54 | 0 | 0 |
| One service later | 42 | 48 | 5 | 769 |

On the 2,160 stops with exterior funding, even requiring the same grant amount, captures and P number leaves 139 unordered pairs matching in isolation and differing when joined, across eight groups. These are comparisons of records. They share histories and do not count as independent statistical trials.

In the selected class of 511 later stops, all six successful final payments predict S with the next P on the ordinary copy. Eight refusals also have that companion. Thus C's test alone cannot predict U’s later timing across that class. The [one-grant](CONTROL.md) and [two-grant](TWO.md) controls separate the causes.

**What this establishes.** A joint payment reads a difference that all the specified fresh separate measurements miss. The alternatives have deterministic replies. Assigning any prior odds to them leaves the isolated replies unchanged. No experimental distribution of preparations is inferred. An ordinary local record of which door comes next suffices. The experiment supplies neither quantum interference nor a free oscillation whose frequency measures rest energy.

Run `python3 -IBS read.py` for the exact comparison. With the reference engine and NumPy installed, `python3 -IB acquire.py` independently replays the releases, the probes and the paid price controls. Both require assertions. The two longer isolated sequences HHHCXCXU and YDVDY are exploratory checks.
