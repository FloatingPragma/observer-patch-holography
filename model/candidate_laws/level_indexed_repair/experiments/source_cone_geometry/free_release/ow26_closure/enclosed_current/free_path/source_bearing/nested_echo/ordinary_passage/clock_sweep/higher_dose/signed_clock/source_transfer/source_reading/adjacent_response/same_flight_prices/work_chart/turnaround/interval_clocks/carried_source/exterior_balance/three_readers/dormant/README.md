# One report at 31 and three different futures

**2a and 2b · Bounded Level 202, seed 1477, q97, at25.** Observer 31 receives a payment from 14 at local credit 105. The incoming five bits are 00101. The latest reports from 0 and 25 read 156 and 113. On the retained probe bought by 52 this correctly predicts the earlier price of two at observer 12. The very next payment takes these reports to 46 at credit 90. **All three continuations below agree so far.**

| Extra payment before the purchase | Which targets occur during the probe? | Receipt ending the probe |
|---|---|---|
| None | 14 reaches 161 before 46 reaches 92 | 327 receives from 270 |
| 270 pays 221 | Neither reaches its target | 327 receives from 270 |
| 268 pays 219 | Only 14 reaches its target | 323 receives from 268 |

The distinction survives any increasing change of local clock labels. Agreement at 31 alone leaves three accounts of what follows. Comparing the earlier payment records at the two relays distinguishes them. This is a retrospective comparison of the books. The relay reports have no demonstrated route to 31 by the time it calls.

[First prediction](PLAN.md) · [Second prediction](HOLD.md) · [Original experiment](../TRANSFER.md) · [270 books](books.json.gz) · [268 books](second.json.gz) · [Replay](check.py)

## How to make the difference

Use the [earlier purchases](../census_native.py) with both reporters and all five detector bits. Before the purchase, give one unit to a relay that has one receipt and has never paid. Either park the unit immediately as a control or allow one ordinary issue, then park the surplus at its recipient. Parking moves a unit into laboratory custody. Both versions use the same grant and restore all working balances. The payment turns exactly one hand. The laboratory controls the funding and stop. No hand is edited. Both controls reproduce the original probe books and reports throughout.

In the first experiment the extra issue at 270 pays 221. Its next issue now goes to 327. In the [reserved comparison](HOLD.md) the extra issue at 268 pays 219, leaving 323 next. The two destinations start empty. Either absorbs the single mobile unit. One can predict the new probe path from the old route. Follow the old path to its first visit to the chosen relay, then take the new final door. If the probe never reaches that relay the path stays the same. Each preceding payer has the same working balance and door at its turn and the labels cannot steer an issue. The prediction holds on all **72 purchases for each relay**, including cases without a call.

For buyer 52, count only matched transfers along the probe from the buyer. The call reaches 31 at position 15. At 40 the probe visits 270. The fourth new receipt at 14 is at 94. The probe then visits 268 at 132. The third new receipt at 46 is at 146. Diverting at 40 removes both targets. Diverting at 132 preserves the first and removes the second. The transfer positions give causal order on this path. They assign no duration. The endpoint receiving the last payment and the verified one-unit rule establish termination. Silence alone supplies no local deadline.

## How much does the first report predict?

Use the same 24 buyers under retention, replacement and withdrawal. Count the original purchases where the first new receipt at 31 comes from 14. For each paired call the payer, five bits, both reports and the immediate handoff agree. The reconstructed latest counts of **every** reporter at 31 and 46 also agree. No probe visits either end of the extra payment before this handoff. Earlier payment words at the changed relay and its recipient differ, so an observer who can consult them has more information.

| Prior issue | Matching calls | Later answer changed on a matching call | Missing calls |
|---|---:|---:|---:|
| 270 to 221 | 69 | 34 | 3 |
| 268 to 219 | 72 | 31 | 0 |

Buyer 104 accounts for the three missing calls. Its probe reaches 270 before 31 and now ends at 327. Of the 34 changes after paying 221, 28 lose both targets or the only one remaining, and six retain only 46. After paying 219, 16 keep only 14 and 15 lose every target. No case reverses the order of two surviving targets.

With equal counts on the 69 matched pairs for the first relay, a forecast using only 31’s first report can score at most **104/138**. Each changed pair costs at least one error. The [earlier decoder](../transfer.py) attains the bound by always giving the control answer. This limit holds even if one adds the buyer and arm, or all the earlier records in the payment past of the call, with no laboratory disclosure.

On the common 69 cases, one extra binary answer cannot distinguish all three preparations for buyer 52. Naming which relay paid, or neither, suffices for **207/207** using this retrospective rule on the five-bit mask interpreted as an integer.

* No extra issue uses the earlier decoder.
* After 270 pays, mask 13 means 46 alone and mask 5 means neither. Otherwise keep the old answer.
* After 268 pays, mask 5 with report 156 from 0 means 14 alone. All others give neither.

The short rule was selected on these outcomes. The prediction reserved before the second experiment concerned the whole route. These trials test the information available for an order and arrival forecast. They leave the split between propagation and waiting in a measured duration open.

Run `python3 -IBS check.py` here. It pairs the directed contacts, reconstructs the flags and carried reports from the local books and tests both forecasts. Run `python3 -IBu acquire.py` with the native build and NumPy to [repeat both preparations](acquire.py) and compare both service orders against the archives.
