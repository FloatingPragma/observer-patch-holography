# Can a passive mark identify one emission?

**2b · OW-27.** At observers X = 3070 and Y = 2899 there are 40 [comparisons of first detections](FRONT_AXIS.md). In 24, one observer immediately sends the mark to the other. Both detections then require a particular transmission. In the remaining 16 the two first detections are causally unordered. **No choice of a passive opening bit preserving those stops makes a common transmission after launch necessary in any of the 16.** Even when one observer holds the only relevant copy at launch, it can send twice.

[Signed books](return_difference.json.gz) · [Replay](passive_origin.py) · [Reports to a third observer](AXIS_REPORT.md)

## Which experiments?

Use the 1477 preparation at placement 496677 on the bounded Level 202 patch. Take five purchases including blank, four immediate settings and both receipt priorities. Stop X and Y on their respective first receipts of bit 16 after the pulse from 2893. Keep the original funding decisions. No extra reporter or pilot participates. This is a deduction from the signed records. Only the five archived label locations were used in these runs.

A passive change places labels on distinct working even registers, leaves all drains unchanged and never uses the labels to decide a grant. The [service](../../../service.c) makes the same payments in the same local order by induction. Only packet contents and the resulting notes can change. For each station keep the set of possible opening locations whose individual marks it would have. Start with the station itself if even, otherwise the empty set. An issue copies the current set. A receipt takes its union with the sender's set at that issue. The replay matches each contact by directed ordinal and checks every archived packet against the five actual locations.

Immediately before their stops both observers have the same set of **187** possible locations. They also have identical sets just afterwards. The locations newly present are exactly the alternatives that keep the two first detections fixed.

| Purchase | Possible locations for the detected bit | Settings with an essential shared issue, ordinary priority | Reverse priority |
|---|---:|---|---|
| Blank or 4230 | 10 | 4, 8, 10 | 4, 8, 10 |
| 3633 | 12 | 4, 8, 10 | 4, 8, 10 |
| 1350 | 54 | 4, 8 | 4 |
| 1852 | 56 | 4, 8 | 4 |

**What counts as essential?** Trace paths from copies held at launch through local retention and actual payments carrying the bit. A particular issue is essential to a packet if every such path to that packet includes it. On copying, add the issue to the sender's essential set for that packet. When two marked histories join, intersect their essential sets and take the union of their possible launch stores. An unmarked history contributes no path. Induction gives both answers, including paths that use an older stored copy. This is a test of information flow on the recorded contacts. Physically cancelling a payment could also change later contacts.

A second test follows each first detection backwards through the sender's **first acquisition** of the bit until reaching a store held at launch. These two paths share an issue exactly in the same 24 comparisons. Across the 40 comparisons the replay checks 1,136 choices of a location, with repetitions across settings. In all the positive cases the earlier observer's very next posting carries the mark to the later one. The two observers' own records suffice to identify that common payment.

## One store, two issues

On 3633 at setting 6, the actual mark from 572 can reach X's packet from stores at 3074 and 3253. Y's packet also admits 2414, 2569 and 2573. Only two replacements, **3452 or 4220**, reduce the union to one station, 3253. The same two choices work on all four settings of 3633. No other purchase in the table permits this reduction. At setting 6, either choice gives these first acquisition paths.

| 3253's credit when sending | First acquisition path |
|---|---|
| 23 | 3253 → 3074 → 2901 → 2732 → 2569 → 2730 → Y |
| 24 | 3253 → 3434 → 3251 → 3432 → 3249 → X |

3253 receives from 3074 between the two issues. Both paths originate from the same store, yet one starts a receipt later on its owner's clock. On settings 4, 8 and 10 these replacements instead give six, five and five essential shared issues.

## Could the same newly sealed page settle it?

At their two stops X and Y cannot both retain one original sealed after launch, for **any** passive placement. A common writer must be a receipt in the causal past of both stops, including the stops themselves, where a label could be new. The replay finds only three possible sets of opening locations at such a receipt.

1. The 185 locations X already has at launch.
2. The 187 locations both observers have just before their stops.
3. The full set both have at the stops.

Sealing requires exactly two of the chosen labels to be present. A station with exactly two [seals its own pair before copying](../../../SPEC.md#observer-notebooks-and-agreement) when the second label arrives. In case 1, X already owns that page at launch. In cases 2 and 3, X and Y each own a different original by the indicated point. Retention prevents subsequent replacement. This leaves older shared pages and information carried by other readings possible.

Run `python3 -IBS passive_origin.py` here. A shared payment proves a link in the transfer of the mark. A single optical wavefront, its calibrated delay and its direction require further evidence.
