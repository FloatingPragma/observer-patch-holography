# A reply with exactly one departure

Can a later, repeatedly issued reply explain why 312 counts two credits to 444, while 444 counts four to 312? The instrument enrolls just **one actual request payment and one actual reply payment** in each direction. Emitting either mark gives the sender no persistent copy. A home can send that mark again only after receiving a copy through ordinary paid service.

**2a · Preparation.** On bounded Level 202 opening 1501, use the same two source placements, three enrolled cut receipts and three-home funding schedule as the [six-echo survey](../README.md). Each ordered pair gets its own trial. A request is emitted on the first paid issue following the caller's enrolled local receipt. After the responder first receives the request, it labels its first outgoing payment. The caller waits for a positive receipt carrying the reply. The readback records the four actual tickets, the caller's elapsed credits and the responder's interval between receiving and replying.

| Caller → responder | Enrolled reply ticket | First return ticket | Caller credits |
|---|---|---|---:|
| 312 → 444 | (444,1,685) | (371,0,689) | 2 |
| 444 → 312 | (312,2,681) | (511,1,676) | 4 |
| 312 → 724 | (724,1,648) | (371,0,690) | 5 |
| 724 → 312 | (312,2,681) | (813,1,644) | 5 |
| 444 → 724 | (724,1,647) | (515,1,693) | 5 |
| 724 → 444 | (444,1,686) | (813,1,644) | 5 |

**2b · Interpretation.** All six requests and replies arrive on both placements. Each injected reply follows its request receipt by one responder entry and zero responder credits. The observed counts repeat the previous six comparisons even with only one possible request departure and one possible reply departure. A fixed clock scale at each home still cannot make all three sides reciprocal. Identifying the originating payment does not restrict the subsequent route to one path. Copies can branch and queue at relays, and each measurement starts at a specified local event. A physical distance or area needs evidence for how those effects enter the observers’ reconstruction.

**Verification.** The blank carries zero marks. Under the same funding, requests directed to the first paid neighbor return in one local credit for 312→371, two for 444→515 and one for 724→643 on both placements. For each mark, the cold reader independently identifies the original paid issue from the enrollment rule and local journals. On every subsequent issue, the bit must be present exactly when the original payee's receipt can reach that issue by forward transfers and journal order. Every incoming payload must equal its sender's issue. All other words and all cut-home stage dates must match the ordinary native service. [Dated measurements](records.json) · [Plan](PLAN.md)

Run `python3 -I -B measure.py` to replay the native books (NumPy and a C compiler). Run `python3 -I -S -B verify.py` for the independent standard-library readback. The native adapter instruments only packet labels and the receipt that arms the responder. [Detector](measure.py) · [Local tag conditions](single_tags.h) · [Readback](verify.py)

Using these six first returns as reciprocal distances gives two equal sides and one shorter side. A [bound on the local clock rates](SHAPE.md) specifies how independently timed observations could exclude that interpretation.

[Four observers](four_observers/README.md) exchange all twelve directed questions. In a separate joint exposure, 312 times two three-leg routes from one launch.
