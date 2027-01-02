# Can one change in the repair upset the pair price?

**2a · OW-02 · Research control.** On the [two resting captures](../../experiments/particle_identification/energy/rest_pair/README.md), W can buy the same witnessed job for two fewer grants with both captures than with neither. A change in how receivers handle simultaneous arrivals preserves the price of each single capture and breaks the pair prediction. A later payment exposes what the total bill alone misses.

[Bounded checker](collision.py) · [Input and reference books](../../experiments/particle_identification/energy/rest_pair/reset.json.gz) · [Ordinary service](../../SPEC.md#opening-and-service) · [OpenWave test](https://github.com/openwave-labs/openwave/blob/3cb321c0dd9043a0a992f0fa19955de76ae9b6f5/MODELS.md?plain=1#L104) · [M10.2 review](https://github.com/openwave-labs/openwave/blob/3cb321c0dd9043a0a992f0fa19955de76ae9b6f5/openwave/xperiments/m10_oph/research/findings/m10_2_maintainer_review.md#L139)

## What W and the next recipient can check

Take the two receipt priorities on the bounded Level 202 laboratory. Use both ordinary flight routes, each alone and neither. On each release leave the probes off until the repair clears. A and B are the initially vacant traps 32676894 and 32674330. The flights end with exactly the requested captures. No unassisted issue can follow from the resulting holdings.

Send the same two probes from 32676891 and 32674325. On separate copies bid zero, one or two grants at M (32674307). Then K (32674309) pays W (32674310). W reads its incoming contacts. A receipt from M followed by K is a success, confirmed by W paying 32674305. K alone is a miss. W uses no trap count. Its clock is its receipt order. No physical duration is inferred from the service schedule.

**Change one local operation.** When two or more payments reach a vacant receiver in one half-service, move its ready door by one place backward or forward before it next pays. The sign is the same everywhere. The ordinary rule leaves this door unchanged on receipt. Keep the graph, initial records, funding, stock conservation, issue rule, intake priority and observer tests fixed. This change respects cyclic relabeling of each local door triple. A second control applies the same change even if the receiver is occupied.

| Receiving rule | W's first winning bids, blank / A / B / both | Arms reaching their own rule's blank endpoint at the matched spending | M's next recipient after both |
|---|---|---|---:|
| Ordinary | 2 / 1 / 1 / 0 | All four | 32674310 |
| Backward on vacancy | 2 / 1 / 1 / 1 | Blank, A, B | 32674328 |
| Forward on vacancy | 2 / 1 / 1 / 2 | Blank, A, B | 32676868 |
| Backward on every multiple arrival | 2 / 1 / 1 / 1 | Blank only | 32674328 |
| Forward on every multiple arrival | 2 / 1 / 1 / 2 | Blank only | 32676868 |

Each row holds on both priorities. Both probes reach M together only with the two captures. Ordinary M then immediately pays W through door 1. Moving back starts at door 0 and one further grant reaches door 1. Moving forward starts at door 2 and requires two further grants. Thus the **first bid** contrast against blank, in units of the single A saving, is 2, 1 or 0. Calibrating A once to 511 keV gives an ordinary pair contrast of 1,022 keV in equivalent work. The altered rules fail that comparison even though the same flights reached the traps.

## Could another route buy W's job for less?

**The measured bids are minima over all funding locations after the probes clear.** Keep the same opening, two probes, one closing grant at K and successful job. Charge every additional grant, including any new outside supply. Allow adaptive bids and any legal payment routes through clearance. A successful route need not restore the apparatus.

Call the payee 32674305 D. After the fixed probes, the holdings at (M, W, D) are 000 on blank, 100 on either single and 110 on the ordinary pair. The pair has already delivered M’s receipt to W. Both altered directions give 100 on the pair. These are reconstructed from the books before bidding.

1. Each working station keeps its last unit. From a cleared opening, all previously occupied stations therefore retain at least their opening holdings. Each newly occupied station costs at least one admission somewhere. Collection losses can only increase that cost.
2. The witnessed job requires M to pay W and W to pay D. All three must end occupied. If M and W held $m,w$ after the probes, a bid of $b$ plus the closing grant must cover at least $3-m-w$ vacancies. This gives ordinary bid bounds **2, 1, 1, 0** and at least one on either altered pair.
3. On the forward vacancy rule, M’s next customer is 32674328. That station’s next customer is the vacant 32674317. Both M and 32674328 are already occupied. Even engineered simultaneous arrivals cannot redirect either before its first payment, since the rule only turns vacant receivers. M must issue to reach W. The intermediate station must issue by clearance, even if it already did so before receiving from M. This fills **one more vacancy**. The forward pair therefore costs at least two.

The recorded M bids attain every bound for the ordinary and guarded rules. For the two unguarded controls require the bid to clear before K receives its one closing grant, as in the test. A cheaper bid could use at most one grant. From a cleared opening a single grant produces at most one moving surplus, so no two payments can arrive in the same half-service. The separate closing grant has the same constraint. The first-door argument then applies. We make no claim for overlapping funding phases under the unguarded change.

[JobPrice.lean](JobPrice.lean) proves retention, protection of the first recipient, the forced extra receipt and the price inequalities on projected books. The [checker](collision.py) supplies the post-probe holdings, next doors, reciprocal receipts and winning bids. The proof uses balance over the enrolled working system with any losses counted, as in [RestWork.lean](../../experiments/particle_identification/energy/rest_pair/RestWork.lean). The schedule argument for the unguarded case is given above. The proof establishes the minimum number of grants for this job. It assumes no sum of capture values and fixes no physical price for other instruments.

## Why compare a later issue?

After the first successful job give one grant to each initially empty trap still needing compensation, and bring M's cumulative direct grants up to two. This stage uses the known preparation for restoration. Counting both probes and K costs 7, 6, 6 and 5 grants after the rest cut **by design under every rule**. These totals alone test nothing. Conservation fixes the cost of reaching a common lossless endpoint if reachable. The [ledger proof](../../experiments/particle_identification/energy/rest_pair/RestWork.lean) uses that premise.

Audit equality of each holding, next issue door and next lane with the corresponding blank. With the vacancy condition both controls leave exactly M's door different on the pair, and preserve both singles. On a fresh copy give M one grant. The next issue and its matching receipt separate all three cases as shown. Without the vacancy condition even the singles fail the endpoint audit. In the forward version the blank's next payment reaches 32674328 while each single reaches W. A single later payment need not detect all door differences. No inference of nonadditive stored energy follows when restoration fails.

[Can extra spending repair the discrepancy?](RESTORATION.md) Neither guarded change can restore the blank endpoint and deliver both of W’s receipts under any further nonnegative funding. Keeping only W’s outgoing ticket makes both pass.

## Reproduction and limits

Run `python3 -IBS collision.py` here and check the proof with `lean +leanprover/lean4:v4.29.1 JobPrice.lean`. The replay needs only the Python standard library and the compressed original input above. It independently reconstructs unmarked issue and receipt directions from the stored openings, checks every ordinary flight, probe and bid through the closing job, and checks the ordinary successful compensation branch. It rejects any transfer outside the enrolled contacts or failure to clear within the bound. The additional payment stops after the first issuing half-service. Altered rules and that final challenge are calculations on the openings. They were absent from the original archive. No native calls or coherent amplitudes enter this reconstruction.

The [original plan](../../experiments/particle_identification/energy/rest_pair/PLAN.md) and prices were known when designing this control. It is a retrospective test of joint work delivery. It leaves open the independent origin of the apparatus settings, including the empty meter and the adjustments to unused guides. [The saturated meter](../../experiments/particle_identification/energy/rest_pair/README.md) already changes the contrast. A held work unit alone establishes neither electron identity nor inertial mass. The result gives no validation of the earlier pinned candidate or new OpenWave award.
