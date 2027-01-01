# One earlier payment, two later gaps

**2a and 2b · Bounded Level 202, seed 1486.** Observer 38 has already paid 23. Can they predict how many working issues 40 will count between two identified receipts? In 80 matched pairs the entire history of payments leading to the comparison agrees. At 38 one extra entry in the local funding record predicts **two instead of three**. Observer 23 can answer independently one intake later.

[New records](one.json.gz) · [Check](earlier.py) · [Relay proof](../../../../../../../../../../../../../../openRSI/switch/transit/intake/dial/radar/inquiry/gateway/VISITS.md) · [Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=earlier-grant)

## Which records are shared?

Take a visit by 23 to 10. Match the last payment from 23 to 40 before it and the first one after it. Observer 40 counts its own working issues between those receipts. The other orientation uses 3, 8, 21 and 19 in place of 38, 23, 10 and 40.

In the [original panel](README.md) the relay's signed book through the visit and the sponsor's through the earlier receipt leave 40 ambiguous classes among 14,092, covering 420 visits. We keep the same opening doors, priority, starting sponsor, arm and intake number. At the last side payment from 38 to 23, ask 38 for two readings. How many entries has it made through that issue? Has the laboratory already given it a later grant, excluding the opening single?

| Entries | Later grant recorded | Gap at 40 or 19 | Visits |
|---:|:---:|---:|---:|
| 94 | No | 3 | 180 |
| 95 | No | 3 | 180 |
| 95 | Yes | 2 | 20 |
| 106 | Yes | 2 | 20 |
| 107 | Yes | 3 | 20 |

The entry count separates 20 classes and the grant flag separates the other 20. In the latter 20 even specifying the opening single and tracing every payment predecessor still leaves a choice. Start from both book ends, include all earlier local entries and follow each incoming payment to its issue. Repeat to closure on all eight workers. The signed words here name incoming and outgoing contacts. The [funding log](../../../../../../../../../../../../../../continuation.py) separately attaches a grant after entry $c$ to entry $c+1$. Thus the sender has that information by entry $w$ exactly when $c<w$. The relay receives no automatic report of that funding. This is a comparison of books. A difference in local funding is a real difference in the preparation.

## A prediction on new releases

Use the first single at 21 or 10 in the [ten settings](../README.md) and both priorities. At the end of the intake reaching receipt $m$ at 38 or 3, give zero or one extra unit. The original example used 48. For the follow-up use 60, 72, 84 and 96. Predict an extra issue before the sender receives again and a gap of two on the funded branch. Predict a receipt next and a gap of three on the other.

* At 38 both branches first issue through doors 2 and 0. That second issue pays 23 at entry $2m-1$. There have been $m$ receipts and $m-1$ issues at the initially empty worker. One unit stays there. Only the grant can cover another immediate issue.
* At 23 take the second visit to 10 after receiving that payment, two intakes later. Only 40 pays into this intake. The traced payment histories through this visit and the preceding receipt at 40 agree exactly across the two branches.
* Before 38 pays 23 again it must issue through doors 1 and 2. The new issue to 23 needs three more receipts without the grant and two with it. We checked where that issue lands. Only on the funded branch does it reach 23 in the intake immediately following the visit. The [relay rule](../../../../../../../../../../../../../../openRSI/switch/transit/intake/dial/radar/inquiry/gateway/VISITS.md#finite-implication) therefore gives gaps three and two respectively. The separate count at 40 agrees in every pair.

All 160 records agree under both service traversals. The thresholds repeat the same part of the cycle across related preparations. These are exact comparisons on that menu. They give neither independent statistical samples nor elapsed durations. An earlier prediction by 23 using the funding flag would require a report. Using its next intake, 23 already has a forecast before issuing the return.

Run `python3 -IBS earlier.py` here. With the simulation dependencies use `python3 -IB earlier.py --fresh` to regenerate both traversals and check the stored bytes.
