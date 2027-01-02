# Who paid for the missing loop?

**2a and 2b · OW-26 and OW-27 · bounded opening 1477, low.** When donor 3633 replaces 4230, two transfers disappear from the interval between credits 18 and 19 at 3251. **The two observers on that loop already paid one another during preparation.** Their receipts predict which part of the later route will disappear. The dispatch order follows from a general cancellation rule.

[Experiment and matched jobs](CROSSING_RETURN.md) · [Signed books](crossing_return.json.gz) · [Terminal controls](aperture.json.gz) · [Replay](loop_work.py)

## Read the preparation before launching from 2893

Start at low clearance. Read each observer's successive issues from its book to find its next outgoing contact. Follow one isolated unit from 2893 on those lists to the first vacancy, 3422. This reference trail uses 91 distinct directed contacts, comprising 44 reciprocal pairs and the final three transfers. No later pulse data enter the reference.

On fresh copies use the common purchases and one of the 209 donors that fill 4230. Separate tests give the same occupied seats and the same payment from 4230 to 4027 on demand. The laboratory supplies the cut before the pulse. At this cut, mark each reference contact for which the receiver has recorded payment since low. Strike those contacts from the reference in place. **The remaining list predicts every directed transfer in order** on the pulse from 2893.

| Payers recorded at 3253 during preparation | Advances modulo three at 3253 and 2893 | Donors | Pairs struck | Pulse transfers |
|---|---|---:|---:|---:|
| None | 0, 0 | 42 | 0 | 91 |
| 3436 | 1, 0 | 3 | 1 | 89 |
| 3074, 3436 | 2, 0 | 90 | 5 | 81 |
| 3434, 3436, 3074 | 0, 2 | 74 | 44 | 3 |

These two shorter ways to predict the **length** were found on this panel. A phase advance counts issues modulo three. At 3253 a complete turn alone looks like no change. Its receipt count separates the two. Silence here requires the supplied cut. The full rule and both shorter readings also agree on 20 earlier grant and detour tests per intake priority, eight with 91 transfers and twelve with 81.

## Why closed loops cancel

Use a cleared opening with fixed successive outgoing contacts at each observer. Assume each payment buys one credit at its recipient, grants only add credits, and clearance retains one extra unit per newly filled vacancy. Consider the reference trail and a cleared preparation from this same opening. Require that the preparation leave the reference destination vacant. The reference stops there and touches no other initial vacancy.

At each observer keep the **shorter prefix** of the two outgoing lists, counting repeated payments separately. Call these shared issues. They form a balanced circulation. Indeed, at each observer take the account with fewer issues. It includes every shared incoming payment. Unless it filled a vacancy there, its issues cover at least that many receipts. Where it filled a vacancy the other account never visited, so there are no shared receipts. Thus shared issues cover shared receipts everywhere. The sums agree, giving equality at every observer.

Delete shared issues from the reference trail. Each consecutive deleted stretch must return to its start. If it reached a different observer and stopped there, balance would leave an unused shared departure there. That departure comes before any unshared one by the prefix rule. Each remaining departure therefore joins the previous one correctly and uses the next contact after preparation. With every intermediate seat occupied and the destination still vacant, this is the actual isolated pulse. The argument uses local payment order throughout.

For **any** fixed additive prices per directed contact, the price of the shared prefixes plus the price of the residual pulse equals the reference price. Here each reference direction occurs once, so marking one receipt per direction suffices. The stronger fact that the deleted stretches consist collectively of reciprocal pairs is checked on these books.

## Controls and scope

* Donors 4230 and 2279 cost zero and 21 transfers respectively and strike nothing. Of the 61 transfers for 3633 only 3253 ↔ 3436 counts. The later pulse loses precisely that pair.
* Donors 2414 and 2573 pay on reference directions 90 and 93 times. Only 88 distinct directions count in either case. Subtracting all payments would even give a negative length for 2573.
* In ten [outside grants](APERTURE.md) filling 3422 itself, the shared contacts carry one net unit from 3062 to 3422. Balance fails in all ten. This control uses the preparation alone.

Run `python3 -IBS loop_work.py` here. Both priorities agree. This is an accounting identity for overlapping payments. It isolates a preparation effect at fixed stored job, leaving the prices, elapsed durations, mechanical energy and any gravitational response to independent measurement.
