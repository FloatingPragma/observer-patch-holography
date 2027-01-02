# The price of finishing the same job at X

**2a · OW-03 and OW-30 · Retrospective, opening 3.** In the [pulse experiment](TURN_PAIR.md), X saved a grant at one stop and spent an extra grant at the next. The second comparison left X pointing to different neighbours. Require the **same final outgoing payment** instead. The first saving survives. At the second stop the bills tie.

[Reader](phase_price.py) · [The undisturbed comparison](FIRST_JOB.md) · [Purchase procedure](../spatial/local_price/acquire.py)

## One buyer and one endpoint

X is 65176 on each bounded Level 202 patch and 2036 on the complete Level 5 sphere. At U, $P_k$ and $S_k$ denote U's $k$th receipts from P and S. Use all twelve launch instructions, both receiving priorities and both patch placements. Each sale uses a separate stopped copy with the neighbours held. The original continues freely.

On **either** stop and on **every** arm have X finish its $(3k+9)$th payment counting from the beginning. This is the largest common target available from the archived twelve-job purchases at that $k$. Use just the prefix to the target. Following a refusal the laboratory admits one grant and X retries. X starts with one resident and no surplus in [opening 3](alias_run.py). During the sale X receives only grants. Each payment above the original resident therefore uses either one earlier surplus receipt or one grant. The measured grant count is minimal. At the target every arm has one resident, the same outgoing history of doors and the same next door. All three payment recipients confirm their parts of the sale. A one-grant advance reduces the remaining bill by exactly one with the purchased entries unchanged.

For $k=5$, let $d$ be 1 after the successful pulse on X receipt 9, 0 without it. At $k=6$ use the pulse on receipt 12 instead. For all tested instructions, $d$ counts successful launches at $3n$ with $n$ and $k$ of the same parity. It is always zero or one. The instrument uses only the endpoint and refusal records to form its bill. This launch rule describes the result.

| Stop | Issues already made | Receipts at X | Further jobs | Price to target | Price of twelve further jobs |
|---|---:|---:|---:|---:|---:|
| $P_k$ | $3k-3$ | $3k-1+d$ | 12 | $10-d$ | $10-d$ |
| $S_k$ | $3k-1+d$ | $3k$ | $10-d$ | 9 | $11+d$ |

At the P stop even the **added** issue and receipt words agree byte for byte across all twelve plans at fixed placement, priority and $k$. At S the extra unit had already been paid out when $d=1$. Buying a fixed twelve more would advance X one job farther in that case. The same-target sale counts that earlier payment. The two results concern different tasks. The [six-job balance at U](FIRST_JOB.md#do-the-two-frequencies-have-energies-in-the-same-ratio) still holds.

## Who can start the measurement?

For all 168 primary stops on Level 5 and the ordinary-priority patches, X can identify the cut from its own book. After issue $3k-3$, take the next receipt in the last priority slot. The reader checks that this entry is exactly the recorded stop. The laboratory supplies the appointment and holds the other buyers.

On **both reversed-priority patches** this local instruction fails. At $P_5$ on the earlier single launch X has exactly the blank prefix followed by one further entry. It cannot know from the shorter prefix alone whether another receipt is coming before its next job. Those 120 primary comparisons use the laboratory stop at U. All S comparisons use it too. No elapsed time or simultaneity between observers follows.

## What the two prices measure

Take two independently prepared copies of the same launch. Test one at $P_k$, the other at $P_{k+1}$. The pair costs **20, 19 or 18 grants** for zero, one or two successful pulses. For example, at marks five and six the early single gives 9 and 10, the late single 10 and 9, and both give 9 and 9. All 216 adjacent comparisons hold, including overlaps. They reuse records. There is no random sampling. A single shot at a fixed P mark cannot separate the double from the matching single. A pair at S costs 18 for all settings.

This measures the grant replacement value available to **X** at selected points in the signal. Its two-specimen ratio is sensitive to the choice of gate. The recipient histories, other balances and whole laboratory are not restored. Across launch settings even at the same P stop, U's first burst of jobs loses precisely the unit X gains. The [rest energy experiment](../../../../particle_identification/energy/rest_pair/README.md) requires a common final work capacity for the apparatus. Its 511 keV calibration cannot yet be applied to these prices.

Run `python3 -IBS phase_price.py` here to check all 576 prices and 576 advance controls. The [primary](turn_both.json.gz) and [secondary](turn_later.json.gz) sets share the same unprobed books at the original stations. The [shifted instructions](turn_shift.json.gz) include both cuts in each release. The reader checks each archive digest through [the original reader](turn_pair.py).
