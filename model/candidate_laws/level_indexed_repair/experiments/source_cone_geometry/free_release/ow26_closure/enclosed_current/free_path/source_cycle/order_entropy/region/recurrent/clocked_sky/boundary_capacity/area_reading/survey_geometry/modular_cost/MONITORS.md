# Can a registered clock locate issue 8?

**2a and 2b · four-home comparison.** Observer 33's eighth issue is after receipt 4 of observer 0 and before receipt 7 of observer 0. This is a sharp causal bracket. In the [three orders](PASSIVE.md) the laboratory finds 0 at receipt 4, 5 or 6 respectively when it inspects the bank as that purchase clears. All three give **identical complete native journals and identical final reports** for each fixed registration.

Use the same reversed-priority Level 2 aperture, warm-up and 864 cleared science grants. Register 0 successively with 7, 33 and 65 on separate copies. With 33 registered, its first three receipts carry 0's reports 1, 4 and 7. On receipt 2, 33 gets the second payment through 0's outlet 0, issued after 0's fourth receipt. Then 33 pays outlet 0 and, on a local grant, outlet 1. This latter issue is number 8, version 10, the third payment through that outlet. The next issue, number 9, goes through outlet 2 to 0, whose seventh receipt matches it. Hence the strict bracket. The intermediate two receipts at 0 involve 7 and 65. Neither sends 33 a reading there.

## What the laboratory adds

| Order within the first window | Credits of 0, 7, 33, 65 at the external cut | Collected so far |
|---|---|---:|
| 33, 7, 7, 65, 65 | 4, 1, 2, 1 | 12 |
| 7, 7, 33, 65, 65 | 5, 2, 2, 1 | 14 |
| 7, 7, 65, 65, 33 | 6, 2, 2, 2 | 16 |

One reading of 0 **selected at that cut** suffices on this menu. The selection itself supplies an extra comparison between homes. The [specification](../../../../../../../../../../../../../../../SPEC.md#opening-and-service) gives the collector inventory without a notebook. The [collector branch](../../../../../../../../../../../../../../../service.c#L94-L98) only increments its holding. There is no reciprocal receipt, credit clock or delivered mark. A synchronized reading of that holding would also distinguish the rows. Its final total of 870 cannot.

## Why passive registrations preserve the ambiguity

Every transfer between working homes touches 0. Its book fixes their order, with one funded unit travelling at a time. The [receipt update](../../../../../../../../../../../../../../../service.c#L34-L73) propagates known credits by maxima and advances the receiving reader. For any fixed registration these updates are determined in that same order. A direct return and its gateway and confirmation fields depend on the two endpoints of the same transfer, including their fixed local issue and receipt prefixes. The credit-200 comparison is updated only on direct transfers involving 0. No sources or pair pages are active here. A collector issue advances its own sender's hand and book and never invokes the receipt update. Moving it across disjoint purchases preserves all these readings. This argument also fixes directed-ticket histories and marks reconstructed from earlier payers.

Even disclosing exact balance leaves the three alternatives. Permute the three five-purchase orders among the windows beginning at science positions 6, 12 and 18. Each starts with the same doors and each alternative ends with the same doors. Each of the six resulting circuits uses every opening–buyer transition four times. Each displayed cut occurs twice in this family. This preserves the aggregate transition counts while changing which outcome belongs to the marked issue.

## All cuts with the same warm-up and books

For unrestricted cleared single grants, project one realizing schedule onto the path list at each home. These lists are determined by the [directed tickets](PASSIVE.md#the-complete-passive-comparison-on-this-aperture). Starting after warm-up, choose any path at the head of every list it uses and remove it there. Every such choice has a completion by ordering the remaining paths consistently. Stopping just after the marked path gives the following exhaustive next-door tuples in order 0, 7, 33, 65.

| Credit at 0 | Possible closing doors |
|---:|---|
| 4 | 1020, 1120, 1220 |
| 5 | 2120, 2220 |
| 6 | 0120, 0122, 0220, 0222 |

The nine settings need not all preserve balance or the other controls. A credit reading at 0 alone does not recover the entire setting.

Run `python3 -IB monitors.py` here in the reference environment. The [reader](monitors.py) checks the eight archived and five additional circuits with both traversals and all three registrations, 78 native trials. It compares the four expanded journals, including local grant positions and delivered marks, and the final native report, including its history digest. It uses the [original archive](passive.json.gz) as the signed reference.
