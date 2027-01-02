# Moving one grant hides a phase difference

**2a · OW-03 and OW-30.** Give the same two grants. At the primary appointment D can distinguish the two relative signs. At the intervening appointment **all 224 pairs give identical signed pages at D**. Both appointments can be set by events at the grant sites themselves.

[Forecast before the runs](PLAN.md) · [Replay](read.py) · [New archive](between.json.gz) · [Native comparison](acquire.py) · [Primary experiment and notation](../README.md)

## The deadline and the missed prediction

The central observer receives P, then S, then P. Keep the left grant at release. Move the right grant among those three appointments. Number the P at release zero and take either $d=0$ or $1$ as the first of the two P appointments. Use the [same preparations and appointment limits](PLAN.md). With $a$ middle launches set $h=5-a+d$. D counts complete triples among the first ten closed groups after release.

| Right companion bit at the preceding P | Copies | Preceding P | S | Next P |
|---|---:|---:|---:|---:|
| Absent | 224 | $h$ | $h$ | $h$ |
| Present | 224 | $h-1$ | $h$ | $h+1$ |

The prediction that S would match the next P passed on **224/448**. It failed in every case where the two endpoints differed. The intermediate forecast in the plan gives all 448 counts. The same initial optional receipt and subsequent alternating pairs as in the primary experiment reproduce the first ten groups with exactly $h$ triples. This covers 288 trials on bounded Level 202 and 160 on complete Level 5, including repeat scans.

On the [left supplier C](../output/README.md) use intake $2h$. When the right bit is present and the grant comes at the preceding P, C can already pay D and B. At S and the next P it pays only D before another intake. With the bit absent C pays only D in all three cases. By the end of the next round all three have paid D, B and U once each in that order. Both the deadline and the accumulated output forecasts passed on **448/448**. The first bill cannot determine D's entire answer.

At S change only the right launch. Exactly **seven of 52** individual signed pages differ in each pair through the 40-service recording window, the seven distinct right circuit stations. The left and central pages agree, including payloads. This comparison concerns signed operations. A separate exchange of the histories behind those operations can carry more information.

## How to run it with local triggers

Before release, choose appointment $k$ and the delay. Count each named contact after the launch payments. At the end of the local receipt or issue group containing the specified contact, supply the credit. The commands are laboratory grants with the same fixed amounts in all cases.

| Local action | Bounded 202 | Complete 5 |
|---|---|---|
| Left grant | 65278 receives payment $k$ from 65275 | 1646 from 1645 |
| Right grant at P number $k+d$ | 64768 receives payment $k+d$ from 62081 | 2028 from 1963 |
| Right grant at the S after that P | 64768 issues payment $k+d$ to 65153 | 2028 to 2041 |
| Start D's count after the group containing receipt $k$ | 65252 from 65255 | 1616 from 1623 |

The S version credits the right station one service earlier than the central instruction. It cannot spend in between. During the intervening receive step the extra balance changes no issue, receipt, hand or carried label. After either command the balances agree. No service duration enters the rule. The [local rerun](acquire.py) matches **all 52 signed continuations on each of 1,216 trials**, comprising 320 original, 448 delayed and 448 intervening starts. These are reruns of the same preparations. They require neither an instantaneous instruction from a remote observer nor a global laboratory clock.

The presence or absence of a response depends on how the prepared system is probed. Ordinary transfers explain the result. It neither times a free quarter period nor identifies a quantum phase operator. See also the [sender clock](../witness/README.md) and [unprobed route](../free_wave/README.md).

Run **python3 -IBS read.py** here. In the reference environment run **python3 -IB acquire.py** to repeat the central grants and **python3 -IB acquire.py --local** to repeat all three schedules using the grant sites' own contacts.
