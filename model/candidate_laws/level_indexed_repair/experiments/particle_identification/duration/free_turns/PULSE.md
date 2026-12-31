# Can another observer count the changes in the return at 52?

**Observer 178 selected which of three payments to relay. Each later selection delayed the instrument's response by one calibrated increment.** At 16 the predicted ordering held on all 275 settings, including 154 deliberate misses. A second construction recovered all twelve equal increases in the return at 52 without the original calibration equations.

This is level-indexed repair v0.1, bounded Level 202, q97, seed 1477. We supply the first exits by paid turns and the opening purchase. The orders follow directly from the books. The durations include handling and assume positive, additive passage delays that repeat on matching local histories. Even then the time **between two incoming credits** at 178 can vary. The final law, proper time and rest mass remain open.

## 1 · How the clock disturbed the return

Funding 0 with 57 grants sent another payment to 52 from 35 before the reply from 79. We kept that run in the [pulse archive](peer_pulse.json.gz). Moving the purchase to 221 and buying nine grants allowed a meeting at the short setting. Extending both arms by two outward and return pairs let 48 reach 29 early. Observer 16 heard 29 and paid 7 before hearing 7. Both original settings remain in the archive.

For the [first test](PULSE_PLAN.md) we bought five grants at 221. It paid 178, 270 and 176 in that order. The first payment through 176 went to 137 and on to 52. The second returned to 221. Station 270 paid 221, 327 and 325. The last two payees kept their payments. Another path through 225 and 274 ended at 331. This left the early return free of extra payments on every tested route. Later traffic can revisit the apparatus.

## 2a · What the listeners expected

Observer 178 received three payments from 221. Its first three issues were one of these rotations.

| First three payees | Which receipt sent a payment to 139? |
|---|---|
| 139, 225, 221 | First |
| 221, 139, 225 | Second |
| 225, 221, 139 | Third |

At 52 mark X when 33 pays, and Y when 79 replies. Call their interval \(T_n\) on setting n. This path continues to 16 through 35, 18 and 7. The selected pulse reaches 16 from 29. The listener at 16 needs no route index or service date. It checks which payments it received before it first paid 7.

| Opening at 16 | Five grants | Four grants |
|---|---:|---:|
| Heard 7 and 29, then paid 7 | 33 | 88 |
| Heard 7, then paid 7 | 33 | 44 |
| Heard 29, then paid 7 | 33 | 44 |

The table counts settings on the same account. Each opening matched its advance prediction in both orders of native service. A joint intake orders two receipts. It does not identify their dates.

**Five grants.** Fix one of the eleven lengths on the side through 29. At the three meetings compare the first receipt at 176 from 221 with the first at 106 from 139. Call the second date minus the first D. To compare the paths, follow each to the same receipt at 7 from 16. The 176 path outside X to Y has the same delay labels in all three meetings. So does the 106 path. Hence D changes by the change in \(T_n\). The different launch phases and the selector's own response are included in D.

## 2b · Recovering the increment from the new payments

**Four grants.** In the [second test](PULSE_FORK_PLAN.md) we moved the start of the comparison onto one shared receipt. Now 176 first pays 221 and only then pays 223. Both paths start when 221 hears 176. One passes through the second payment to 176. The other passes through the second payment to 178. When 178 selects the third credit, it pays 221 on the second and receives the third in reply. We kept the [176 releases](peer_common.json.gz) separate from the five-grant test.

For each of 44 pairs of settings j and s, put \(n=1+j+s\). Compare the two meetings, with the second pulse selected at n and the third at \(n+1\). On each release write the path through 52 as the sum of the return T and the rest L. Write the path through 178 as R. Both end when 7 hears 16. Subtract the two path equalities to get

\[
T_{n+1}-T_n=(R_3-L_3)-(R_2-L_2).
\]

A term cancels only with the [same local description](PEER_MEMORY_PLAN.md) including the paid setup at both ends. Ten signed terms remain on the right. Their labels fall into three groups of settings.

| Pairs of meetings | Consecutive changes covered, by starting n |
|---:|---|
| 20 | 1 through 8 |
| 10 | 5 through 10 |
| 14 | 7 through 12 |

Within each group the same ten terms recur. The groups overlap in n. Thus the twelve changes are equal. The [independent check](../../../../test_clocked_target.py) walks the payments forward and eliminates the 88 path equations over the rationals. Neither calculation uses a count of links as time.

Only now compare to the [earlier calibration](PEER_SCALE.md). All thirteen intervals agree term by term, including the intervals in the 154 deliberate misses. The [crossing comparison](PEER_CROSS.md) gives the sign \(g=T_2-T_1>0\). Its bound \(12g<T_{13}<19g\) applies on the separate 68-transfer work purchase. The five-grant instrument therefore changes D by g per selected credit. The four-grant calculation recovers the spacing independently. It uses the earlier crossings for the sign.

## Which part of the reading is the clock?

In the four-grant meetings let F be the date of the second receipt at 178 from 221 minus the date of the second receipt at 176 from 221. Let R' run from the selected receipt at 178 to the first receipt at 106 from 139. Let W be the interval at 178 from its second to its third receipt from 221 when the third is selected. The rest of both paths cancels in each pair, giving

\[
g=W+(F_3-F_2)+(R'_3-R'_2).
\]

The first correction compares how the two branches start. The last compares how 178 and 139 respond. If the total correction is bounded by b, then \(|W-g|\le b\). Each correction alone can change the answer. Here are possible dates in a common arbitrary unit with \(g=2000\). Each row works for all 44 pairs.

| Dating | Change in F | W | Change in R' |
|---|---:|---:|---:|
| Equal offsets | 0 | 2000 | 0 |
| Register the second credit earlier | −490 | 2490 | 0 |
| Register the third credit earlier | 0 | 1510 | 490 |

**Check against all the books.** Use the [same construction of ordered dates](PEER_CROSS.md#how-much-of-the-interval-is-travel) for the 83 earlier releases and the 275 tests. Distinguish the issuing order at the funded 221 from the earlier fork when assigning heights. At ties the longest chain now has three steps. Give a receipt of rank k and height h the date \(1000k+h\). In the second and third examples advance the indicated receipt from 221 by 490 only where 178 started by hearing 221 and paying 225. In each example put every issue 500 before its receipt. The [reader](peer_pulse_read.py) checks strict local order and all 49,198 passages against 1,481 repeated or individual delay labels. The examples establish ambiguity even with uniform transit. The ranks and heights serve only to exhibit possible dates.

A separate measurement of both offsets, or a bound on their sum, would test whether the pulse spacing itself transfers. No conversion to seconds or mass follows from the count.

## Replay

Run `python -IBS peer_pulse_read.py` from this directory. With the native dependencies run `python -IB peer_pulse.py` and `python -IB peer_pulse.py --common` to replay the [acquisition](peer_pulse.py) in both service orders.
