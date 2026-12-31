# Two returns compare intervals on the same contact

**Observer 27 can predict what 44 will read next from a single payer.** On the 400 preparations specified below, 44 got both promised receipts at the predicted credits, with the predicted payers between them. The predicted path changed three times. One of those changes shortened the inferred interval while leaving **both observers' entire signed books unchanged**. [A page from 5](PAGES.md) carries the distinction to 44.

This is level-indexed repair v0.1, the bounded Level 202 patch, seed 1477, on the same account as the [work comparison](REMOTE.md). The final law remains open. The receipt counts come from the law. The durations below require repeatable local responses, including processing. Physical proper time remains open.

## 2a · The call before inspecting 44

Begin both books after the original single grant from 27 has cleared. On each copy buy one grant at z and settle. Then buy six at 10 or 69 and settle. No one intervenes in flight. The caller at 27 uses its first incoming payment since the common cut. It sees neither the identity of the laboratory buyer nor a new starting signal on the second purchase. An early issue to 44 or an unrecognised payer gives no call.

| First payer at 27 | Predicted arrival numbers at 44 for the first two payments from 27 | Payers strictly between them | Interval forecast |
| --- | --- | --- | ---: |
| 12 | 1 and 3 | 67 | Seven returns |
| 44 | 3 and 6 | 69 then 67 | Three returns |

The numbers count receipts from the common cut. The [advance plan](TWO_CLOCKS_PLAN.md) specifies how we chose the primary domain from the earlier unperturbed books. Work back from the second arrival at 44 along the signed entries and through each payer. For the launch at 10 this takes 20 stations. For 69 it takes eleven. Exclude preliminary purchases predicted to touch the original past, including the grant and the final recipient. We made the selection using the earlier [one-grant forecast](REMOTE.md). The new books verify where the purchases actually went.

| Later purchase | Primary cases | Correct arrival numbers and intervening payers | Same signed past | Same path and response arguments | Predicted duration recovered |
| --- | ---: | ---: | ---: | ---: | ---: |
| 10 | 196 | 196 | 190 | 193 | 195 |
| 69 | 204 | 204 | 204 | 204 | 204 |

**All settings.** Of the 544 calls and abstentions, seven settings at 69 were known controls. Six of those gave correct readings and one gave no call. On the other 537, the rule made 422 correct predictions, two errors and 113 abstentions. In both errors z was 12. The earlier purchase had already reached 27 and 44. Observer 44 heard 27, 69, 67, 27. The caller expected 27, 67, 27. Neither error is in the primary domain. The 400 selected comparisons include the six reused successes. The 394 new ones gave 394 exact predictions of the signed readings. These are counts of designed preparations, with many shared histories.

## 2b · The unit and the actual paths

Match payments by directed contact and ordinal in the two books. Each has its own date. For an incoming payment and each immediate issue use the [passage model](PAYER.md). The positive difference repeats for a specified payer, station, ordered intake, exit, burst width and slot. Allow a separate response for a station when the laboratory funds it directly. The first intake is included here. The path stations start occupied on the measured preparation. The primary earlier purchases leave the original stations untouched. A dependence on earlier history at fixed arguments remains an alternative.

Calibrate exclusively on two earlier 97-grant purchases on separate copies. All numbers in the table start at the corresponding purchase. Each interval contains one intervening reply on the same link.

| Purchase | Observer | Direct return |
| --- | --- | --- |
| 46 | 44 | Second receipt from 27, reply to 27, third receipt from 27 |
| 5 | 14 | First receipt from 5, reply to 5, second receipt from 5 |

Only stations 0, 5, 12, 14, 27, 31, 44, 46, 67, 69, 71 and 96 supply calibration passages. Keep the two sets of payment dates separate. Around each circuit of individual payments the signed sum of delays vanishes. The [reader](clock_read.py) reduces these equations over the rationals. Equal positive delays solve them, since every circuit has as many passages forward as backward. The 413 independent equations from these two purchases force the two observed returns to have equal duration R. Each purchase alone leaves that comparison open. The instruments use different contacts and share a calibration model.

For each tested interval take the sum of its passage terms. Subtract the proposed multiple of either reference sum. A zero remainder establishes the ratio for every positive solution on this panel. The paths in the [plan](TWO_CLOCKS_PLAN.md) give 7R and 3R. Neither calibration pulse alone gives those two conversions. The target books supply the local passage arguments and no fitting equations.

For the original two preparations, 27 makes its first two issues to 44 after one and four local receipts in both cases. Observer 44 counts two receipt intervals in the longer case and three in the shorter. Neither the sender's equal counts nor the receiver's ordering of counts gives the inferred ordering of durations.

## A change outside the old past

When 10 buys, the earlier purchases at 21, 59, 61, 63, 86 and 88 all change the past of the second arrival. A payment not present on the old path can enter the new one. The arguments on the planned path change for 21, 61 and 86. For 61 and 86 the new terms still sum to 7R. For 21 the proposed passage through 0 is absent. The shorter path gives 6R in the same equations. This last calculation was made after scoring the forecast.

Compare 21 and 307. The local books at both 27 and 44 agree all the way through settlement. At 5 the two records differ after the same first receipt from 12 and first payment to 14.

| Earlier purchase | Next four entries at 5 | What changed |
| --- | --- | --- |
| 307 | Receive from 14, pay 0, receive from 0, pay 12 | The payment from 0 can answer the issue to 0. |
| 21 | Receive from 0, receive from 14, pay 0, pay 12 | The payment from 0 precedes the issue to 0. |

A clock restricted to those two endpoint books must tie the cases. A third observer can distinguish them. The shorter interval follows under the response model. It does not show that a freely moving particle ages more slowly.

Run `python -IBS clock_read.py` for the [book checks](two_clocks.json.gz). Run `python -IB two_clocks.py` for native acquisition in both service orders. SHA-256 is `38d698be4412ed8d3192e2fbadad77bb78951cd8b7d8e89407b15182644e693d`.
