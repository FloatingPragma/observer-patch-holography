# Which payments change W’s 89th receipt?

**2a and 2b · Whole Level 0 opening 5007 · worker 35 (W).** Observer 11 can use one contact to predict W’s next intake. **If entry 438 at 11 is an issue, W receives from both 22 and 28. If it is a receipt, W receives from 28 alone.** This entry belongs to the matched past of W’s receipt 88. Both cases have exactly the same four directed payments linking 11’s report to W at 88. The changed payments that separate the outcomes reach W via 28.

[Replay](route.py) · [Original trials](books.json.gz) · [Additional trials](cross.json.gz) · [Report by 11](PREDICT.md) · [Independent stopped control](../../../../../openRSI/memory/LATE.md)

## Which earlier records suffice?

After clearance admit one at 25, clear, then one at 3 and clear again. Admit 96 each at 0 and 1 together. Count entries, receipts R and issues I locally from that release. Give W three after R39 or R40. Give 0 and 1 amounts $a,b\in\{0,1\}$ respectively after their own I300. Allow no further grants. Use either priority. These choices give 16 programs. W scores the intake containing R89 through the issue closing it.

For each local entry at W, take the shortest prefixes containing that entry and every predecessor. Each receipt requires the corresponding issue by ordinal on that directed link. Repeat to closure. This finds the least such prefixes because every extension is mandatory and the finite books bound their lengths. It requires no common stopping time. The comparison uses the matched books, with no presumption that W sees another worker’s entries.

* **With the admission record.** At W’s entry 171, the issue closing R84, those prefixes reach I296 at 0 and I299 at 1. At entry 172, R85, they reach I301 and I303. Thus R85 first includes the decision at 0 if the donor records the admission after I300. One path from that decision is $0\to3\to12\to15\to28\to W$, with directed ordinals 101, 70, 55, 56, 43. The admission bit $a$ predicts whether R89 is alone.
* **With signed issues and receipts only.** Pair the two values of $a$ at each fixed start, priority and $b$. Through W’s entry 177, the issue following R87, the full matched prefixes agree in every pair. Earlier prefixes therefore agree too. At entry 178, R88, the prefixes differ. The sign of 11’s entry 438 suffices. Zero bits cannot distinguish the two answers at fixed settings.
* **With W’s own signed book.** Each pair agrees through entry 179 in ordinary priority and 180 in reversed priority. The first difference is the payer of R89 under ordinary priority. Under reversed priority both start with 28. The next entry is a receipt from 22 or a closing issue.

The route from the earlier report is $11\to14\to13\to22\to W$ with ordinals 73, 58, 59, 44. Each relay receives before issuing. At 11 the issue to 14 is entry 438 after one receipt when $a=0$, or entry 439 after two when $a=1$. The four payments occur at the same respective visits in both runs. Their matches establish the order of the report and R88. The payment entering W at R88 carries no distinction in W’s signed book.

## Where the difference reaches W

Compare the two lawful executions with all other inputs fixed. Number the alternating service visits from zero at release **only to align the replay**. These indices supply no clock reading to the observers. Donor 0 finishes I300 at visit 198. Its next three services use all three slots in both executions. The first different payouts occur at visit 206.

The last column gives a payment present at that visit only with the grant. Its ordinal counts issues to that particular receiver. In the other run the same directed count is then one smaller. In the funded run each payment matches a receipt before the next listed issue. Lists give actual outgoing order, including changes in which door comes first.

| Visit | Payer | Payouts with $a=0$ | Payouts with $a=1$ | Receiver and ordinal |
|---:|---:|---|---|---|
| 206 | 0 | 3, 11 | 3, 11, 5 | 5 №104 |
| 207 | 5 | 8 | 8, 0 | 0 №73 |
| 208 | 0 | 5, 3 | 3, 11, 5 | 11 №105 |
| 209 | 11 | 14 | 14, 18 | 18 №74 |
| 210 | 18 | none | 31 | 31 №58 |
| 211 | 31 | 18 | 18, 28 | 28 №44 |
| 212 | 28 | 31 | 31, 15 | 15 №44 |
| 213 | 15 | 10, 12 | 10, 12, 28 | 28 №59 |
| 214 | 28 | 15 | W | W №45 |

At visit 213, **28 receives one in both cases**. Without the grant it comes from 31, with the grant from 15 because 31 now pays only 36. The extra issue to 15 at visit 212 has advanced 28’s outgoing door. At 214 the single available unit therefore goes to 15 or W. In both runs 22 pays 13 and 21 at 214. With the grant, W closes its lone receipt by issuing to the collector at 215. Without it, W’s next intake occurs at 216, when 22 and 28 both pay W. Their order reverses with priority. This is a difference in the timing and grouping of payments. It establishes neither a unique path of influence nor the identity of a transported unit.

## Why the funding restriction matters

Take any of the eight $a=0$ programs. At W’s R88 the matched prefix at 28 ends at entry 260, I130. In a new replay admit one at 28 after **its own I131**. Every matched prefix through W’s R88 remains identical. Now 28 pays both 15 and W at visit 214. W’s R89 is alone. These eight controls are calculations under a changed input policy. They bound the claim to the stated programs.

Run **python3 -IBS route.py** here. The checker enumerates the 16 programs and the eight controls before opening the completed archives. It then checks the setup and every simulated signed prefix at all 38 workers and scores W’s intake against the completed books. All 16 agree. This retrospective calculation uses the deterministic preparation and funding policy. The [separate nine-worker proof](../../../../../openRSI/memory/LATE.md) permits arbitrary omitted boundary payments from its measured stop. Neither argument by itself establishes delivery of 11’s bit to W before the outcome.
