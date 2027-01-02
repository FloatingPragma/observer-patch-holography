# When does the boundary report preserve the whole region’s information?

**2a and 2b · OW-19 and OW-26.** For each of 16 bounded Level 202 openings, a short list of observers can measure the entropy of three larger groups. The first [registered rule](PLAN.md) missed eight counts. A revised measurement separates precisely the full histories, even with unequal and correlated preparation weights. This is a finite result on the recorded menus.

## What the observers compare

Keep the [two adjustments](../README.md) and pool records from enrollment through final clearance. The laboratory identifies each trial and supplies both endpoints, including which lists are empty. Within an opening the following three reports suffice.

1. At 0, 3, 9, 4 and 6, count issues minus receipts. The five net balances distinguish all sixteen funding choices.
2. On the inside edge of the chosen region, each observer lists its incoming contacts in receipt order. There are 25, 30 and 35 such observers at contact depths 6, 7 and 8 respectively. Drop outgoing words, payloads and the mark separating the two adjustments.
3. For depth 7 only, observer 32 answers one question. Was the third payment **from the end** received from 17? With fewer than three payments the answer is no.

[The replay](pooled.py) maps these reports to the complete two-stage books of all 80, 110 or 145 observers, and back. It verifies both implications on every trial. Summed over openings, the numbers of distinct records agree.

| Depth | Whole interior | Reports above | Omit 32’s bit | Replace ordered rim lists by counts per payer, keeping the bit |
|---|---:|---:|---:|---:|
| 6 | 4,343 | 4,343 | 4,343 | 3,992 |
| 7 | 6,154 | 6,154 | 6,150 | 5,565 |
| 8 | 8,505 | 8,505 | 8,505 | 7,978 |

Thus two trials agree on the reports exactly when they agree on the complete interior. Each class has the same probability on both sides under **any distribution on these trials**. This proves equality of Shannon entropies, their changes and all defined derivatives on that support. For any two weights on the trials the classical relative entropy between the induced record distributions agrees term for term, including infinite values. For a positive reference, the score −ln P(class) on every trial and its average against any first variation also agree. This preserves the classical first-law calculation. It does not identify a quantum density operator or a gravitational source.

Computing frequencies needs neither an exterior starting label nor a lookup of possible starts. Decoding the literal books from a novel report would need a dictionary. The correction was chosen after examining the misses. Its one bit is necessary given reports 1 and 2 on this menu. Another opening may require other information.

## What happened on the held trials

The twelve further openings gave 7,680 continuations with 5,041,496 transfers including absorption. For each detector count wrong class sizes among 23,040 cases and wrong entropy slopes among 144. A slope is checked by an exact ratio of integer products for the four [specified directions](../README.md#reading-the-signs).

| Detector | Wrong counts | Wrong slopes |
|---|---:|---:|
| Registered signed rim, exterior catalogue | 8 | 0 |
| Incoming slots alone with stage labels, same catalogue | 41 | 4 |
| Omit the first adjustment | 3,805 | 74 |
| First entering contact with funding setting known | 9,122 | 96 |

The registered detector counts distinct exterior starts that produce the same rim report across all settings. The true starters at a fixed complete book form a subset, since that book fixes the setting. [All the exceptions](results.json) for signed words are at depth 7 of opening 1511. For each setting 6/0, 6/3, 7/0 and 7/3, starters 105 and 113 give the same rim report, even with the setting known. Each true class is a singleton. Observer 32 records payers 17, 53, 55 or 53, 17, 55 during the later adjustment. The second report by itself cannot recover this order.

Why did all four registered slopes survive? The only error in the summed log sizes is twice ln 2 for each affected setting. Each tested direction reverses sign upon interchanging donors 0 and 3. Both donors have exactly the same error. The error cancels even for any donor-odd linear combination. An absolute entropy or an arbitrary contrast has no such guarantee. At uniform weights **the distinct-starter estimator** and the entropy of the revised report without the bit both fall short by 8 ln 2 / 640 on this cut. These are different from the entropy of the signed rim itself. The signed rim has only 279 classes here, the revised report without the bit 376, and the whole interior 380.

The rim is defined by recorded contacts. Converting its information into a fixed-volume physical area response or assigning a stress to the source requires separate premises. No length or duration follows from this equivalence.

## Replay

Run `python3 -IBS read.py` here. It checks the earlier source books, the single-surplus continuation against every next contact and payload, the registered errors and the revised partition. Each [result](results.json) gives opening, transfers and the three cuts. A cut gives the four error pairs above, full and signed-rim class counts, then counts without the bit and with unordered rim lists. Use `python3 -IB acquire.py` in the model environment to repeat the [held native runs](held.json.gz). The first four openings use the earlier [native archive](../all.json.gz).
