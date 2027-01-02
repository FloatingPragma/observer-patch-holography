# Which readings belong to the same exchange?

**Observer 0 first learns the mark from 56 on receipt six or four. Both readings belong to the second exchange with 7.** On the complete Level 1 sphere the first three payers at 0 are 17, 9 and 7. The other mounting gives 7, 17 and 9. In each, only 7 brings that bit in exchange two. Removing the bit at 56 preserves every earlier entry at 0.

These are readings of [level-indexed repair v0.1](../../../SPEC.md). A pair means one payment in each direction on one working contact, matched by ordinal. A group collects the same numbered pair on each contact at a station. The [timing argument](TIME.md) gives conditions under which every station would agree on the elapsed interval between group midpoints. The records determine which group carries a mark. They leave the spacing of the groups free. Physical proper time, a gravitational cause and the final law remain open.

[Forecast before acquisition](PLAN.md) · [Native runs](acquire.py) · [Signed books](books.json.gz) · [Checks](verify.py) · [Instrument count](ANCHORS.md) · [Change of order](ORDER.md) · [Different preparation at 23](TRANSMITTER.md)

## 2a · Predict the first receipt

On complete Levels 0 and 1 use placement 1, seed 31000 and the ordinary five independent source bits. The [design](design.py) fixes the opening funds, first doors and intake priorities. Run each mounting with the five bits off, all on, and each writer muted singly. On one further release per mounting remove a unit of funding. All 32 releases settle without further intervention. The native service gives the same fingerprint in opposite traversal orders and its records agree with the scalar service.

On the muted books match the first outgoing and incoming payments by contact. Keep the order and number of neighbours at each receiver. For each enabled writer predict the earliest delivery to every other station using just the calibrated contacts, that writer's address and the following rule.

1. Find the shortest number of contacts d from writer to receiver. Count the receiver's exchanges with any one neighbour starting at one. The first marked group is number k = ⌈d/2⌉.
2. Select all neighbours one step closer to the writer. Exactly those deliver the bit in that group. With g working neighbours and the first selected neighbour in position j starting at one, predict receipt g(k − 1) + j.
3. Check that removing this writer alone preserves the earlier local book byte for byte and changes precisely that bit on the forecast receipt. Check every selected and unselected contact in that group.

| Complete level | Working stations | Contacts | Groups K | Units supplied | Single omissions checked at receivers, both orders | With several delivering neighbours | First receipt number changes between orders |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0 | 38 | 54 | 4 | 116 | 370 | 146 | 145 of 185 |
| 1 | 158 | 234 | 7 | 434 | 1,570 | 706 | 651 of 785 |

All 970 paired forecasts retained both the group and the delivering set. These are exact checks over the specified menu. Many reuse a common book. There is no estimate of a frequency in a random population. The contact count is a routing distance. Identifying it with physical range would require another comparison.

### Why the forecast works

Each full turn of three issues pays every working neighbour once. A station of working degree g then receives g payments from a full turn of the opposite lane. At every further turn it has spent 3 − g net units. Even stations need four units to start. Odd stations receive g before their first turn, so need only 4 − g initially. Induction gives exactly the budgets in the plan for K full turns in succession, leaving at least one resident. One unit less at a station cannot sustain all those turns there even with every possible incoming contact paying once per opportunity.

Every opening writer is even. Each receiving station takes the union of the incoming marks with those already held. Thus the first outward payments pass the mark by one contact and the replies can carry it a second contact. Induct on shortest path length. A delivery at that first opportunity must come from a predecessor at distance d − 1, and every such predecessor pays. Opposite lane parity prevents any neighbour at distance d. K includes one spare group beyond the farthest forecast. This argument uses the order of the repair to predict journal entries. The reader needs no service dates.

**Cut control.** Remove one unit at 32 on Level 0 or 152 on Level 1. Every earlier group still matches. In group K the third issue is missing. On Level 0 the affected intake is at 25 or 21 according to mounting. On Level 1 it is at 133 or 139. The receiver makes its next issue after the shortened intake. A later payment cannot repair this earlier comparison.

## 2b · Compare two counts on each contact

At either end record the local credits at the issue and at the receipt of pair k. Average the two numbers, subtract the average for pair one and divide by the number g of working contacts. Repeat with the local issue count in place of credits, dividing by three. On **every** working contact in the fully marked runs both readings equal k − 1 through K. Within a group the raw counters give different positions to different arms. Their agreement on differences follows from the same full turns, so it supplies no independent duration standard.

On this domain, knowing the first marked group and which lane issued first also recovers the shortest contact count from an even writer. It is 2k for another even station and 2k − 1 for an odd station. The opening, ordering and grants are supplied. This result identifies the propagation of five marks on the same records as the clocks. It establishes no continuum field or particle species.

## Replay

From this directory run `python -IBS verify.py` and `python -IBS transmitter.py`. With the native dependencies run `python -IB acquire.py` to repeat the two traversal orders and scalar comparison. The uncompressed JSON has SHA-256 `8fd47338bcbc5292f71ad15d45a6e518e3e5598260fb6d283ef3f424c17c07e4`. It includes the full books through settlement, apparatus rows and fingerprints. The reader matches all 690,852 working transfers by sender, recipient and directed ordinal and checks both copies of each payload. The timing result uses only the first K groups of the fully funded openings.
