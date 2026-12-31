# Does turning the first issue change the clock comparison?

Level-indexed repair v0.1. Use the same settled bounded Level 202 account q97, seed 1477, as the [four-grant comparison](PULSE.md). We supply the openings and the turns. The final law remains open.

## 1 · Turn only the source

Use [the same paths](peer_scale.py) in memory mode, with 56 aimed at 83, 225 at 274 and 178 at 221. Use j from 0 to 8, s from 0 to 4 and the setting n = 1 + j + s at 52. Include both neighbours of n that lie in 1 through 13. At every setting mount 221 first toward 270, 176 or 178. Buy **three** grants there. Record every payment including the mounting payments. End at settlement and repeat in reverse service order.

Expect 221 to pay all three, hear 176, 178 and 270 in that order, then pay the same three again starting in the same direction. Expect 270 to pay 327 on the second receipt. With no fourth grant, the change in starting direction should affect no released local word outside 221. Check through settlement.

## 2a · Hold out 16

At n predict that 16 hears 7 and 29 before first paying 7. At the shorter setting expect 7 alone and at the longer setting 29 alone before that payment. Compare the return from 33 to 79 at 52 with the earlier calibration under the [same delay assumption](PEER_MEMORY_PLAN.md).

## 2b · Test the duration of one passage

At a meeting follow both second payments from 221, one through 176, the other through 178. End on the same first receipt at 7 from 16. Compare the paths on the three openings, retaining the paid records. We expect that changing the start from 270 to 176 leaves both paths unchanged from their first receipts. Moving it from 176 to 178 should change only the first passage through 176.

If the two travel times from 221 keep the same difference across openings, the order reversal at 221 should force a shorter passage from 176 to 223 after one more paid receipt at 176. This would exclude every timing rule using only the two local journals since release, even if it remembers their entire contents. Test separately whether a rule keeping the paid records is consistent, and whether varying travel times can remove the effect. Do not equate issuance order with receipt order at distant homes.
