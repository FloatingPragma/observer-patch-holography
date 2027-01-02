# Who pays 5403 predicts what 6118 counts

**2a and 2b.** Take the [paid experiment at 6118](SECOND_DIAL.md). Use bounded Level 202, opening 1477, placement zero and stock one after joint clearance of 8192 each at 732 and 2124. Three ordinary single grants have the same complete untouched input at 6118. One fixed operation there gives **three different local counts**, predicted by one receipt at 5403. This comparison uses order alone.

[Reader](second_pilot.py) · [Original archive](relay_dial.json.gz) · [New control](second_pilot.json) · [Clock hypotheses](ONE_MORE.md)

## Two payments sent to 6369

On a fresh copy give 6118 one unit at its first new receipt, credit 70, before it issues. When 5873 and 6369 receive those payments give each two units. This is the original closing procedure with the two-unit relay setting.

At 6118 start immediately **after sending to 6369 for the second time**. Count local issues until the next receipt from 5873. Every stop below exists. The reply from 6369 itself is in the next intake throughout.

| Launch | Who paid 5403 at credit 152? | Payments from that receipt to 6118 at 70 | Issues counted at 6118 |
|---|---:|---:|---:|
| 5401 | 5636 | 75 | 0 |
| 5403 | 5172 | 81 | 1 |
| 5638 | 5638 | 139 | 2 |

All results hold at either priority. On the untouched copies these are exactly the ordinary launches with new payers 5873, 5877 and 6369 in that order and no others. Every signed posting and all fields of every incoming packet at 6118 agree. The complete path from its first to last new receipt even agrees on 5403 and 5638. On 5401 and 5403 the complete signed continuations at 6118 agree on **eight of the nine** combinations of trigger receipt and relay setting. On the ninth, shown here, even the final totals per signed contact agree.

The native replay compares the journal and all delivered fields at 6118 through its second issue to 6369. These inputs agree across the three launches. Any predictor confined to them, with no additional information or timing, can achieve at most one third mean success on an equal mixture. In particular, an instrument acting only on a clock reset by the first payer at 70 cannot predict this new question from that reset, even if its dimension is unbounded. This limits an extension of the clock's menu. It leaves the fit to the earlier questions intact.

All three possible payers at 5403 occur. The untouched chains put that local reading before the first receipt at 6118 by matched payments. The same rule works on 4949 and 5172, the two other launches with such an earlier receipt at 5403 and first payer 5873 at 6118. Both give 5172 and count one. Dropping the first-payer condition fails on launch 5636, where 5403 heard from 5636 but 6118 started from 5877 and counts two. The rule is retrospective. The payment chain certifies precedence. It does not send this forecast to 6118.

## Change a single reply after both departures

Focus on 5403 and 5638. The signed records at 6118 continue to match through the second return from 6369 and the ensuing issue to 5877. On two further copies at each launch, withhold or give one unit at 6122 when it first receives from 5877. This trigger is downstream of the issue just named.

| Launch | Without extra unit | With extra unit |
|---|---:|---:|
| 5403 | 1 | 2 |
| 5638 | 2 | 2 |

Here is the reason. Before the original trigger at 6118 the issue counts on 5638 exceed those on 5403 by three each at 5638 and 5879, and one each at 6122, 6124 and 5405. Only 6122 among the last three is used on the tested return. With no extra unit its reply on 5403 detours through 5879 and back. On 5638 it goes straight to 5877. The extra unit permits the direct payment even on 5403.

Number the successive service opportunities from the two funded departures at 6118 as zero. These indices serve to check the order only. Observer 6118 hears from 5877 at 3, sends to 6369 at 4, hears back at 5 and sends to 5877 at 6. On the longer route 5877 and 5873 return together at 13. On the shorter one 5877 returns at 11, 6118 issues again and 5873 still returns at 13. Hence one or two issues. On the separate 5401 trial 5873 already returns with 6369 at 5, giving zero.

## A comparison of two readings

On both launches and both settings of 6122, **5877 has the same entire local journal and incoming packets through credit 94 and its issue to 6118** at each priority. Its credits 92, 93 and 94 are paid by 6118, 6122 and 5636. At 6118 the individual signed entries and payloads through credit 75 also agree under reversed priority. Its credits 73, 74 and 75 then come from 5877, 6369 and 5877. At the joint return this last credit is the first entry of a two-credit intake. No intervention between the two is assumed.

At 5877 denote the successive gaps by $S,V$ and at 6118 by $P,Q$, taking reversed priority. With no extra unit at 6122 the full route for Q on 5403 is

$$
6118\to5877\to6122\to5879\to6122\to5877\to5636\to5877\to6118.
$$

On 5638 delete the excursion through 5879. P runs through 6369 and back. The two inner round trips of the shorter Q are S and V. All contacts are covered by the [earlier echo comparisons](FIVE_RINGS.md).

* With positive directed contact prices including handling, fixed up to units between the two launches at each observer, both $S/V$ and $Q/P$ must be larger on 5403. The extra excursion contributes positively in each numerator. This comparison needs no equal round trips.
* If the common round-trip calibration transfers to these routes, $Q/P=S/V+2$. The count one predicts $4=2+2$ and the count two predicts $3=1+2$. The predicted second fractions at 5877 are $1/3$ and $1/2$. Applying the same relation to the intervention at 6122 additionally requires that its direct payment retains its handling and transit cost when another payment leaves with it.

A clock assigning a duration solely from the matching local records through the named entries cannot give these changes. The count and its switch are recorded. The duration ratios are conditional predictions for an additional clock comparison.

**Replay.** Run **python3 -IBS second_pilot.py** for the signed records. The new archive contains the postings of seven observers from the trigger at 6118 through opportunity 13 for both priorities. The replay reconstructs them from the payment rules. With model dependencies **python3 -IB second_pilot.py --native** repeats the matched trials and control at both priorities and both service traversals, checks full journals and incoming payloads and compares the archive. The intervention was chosen after examining the first paid records.
