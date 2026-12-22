# Can stored work change a distant clock?

[Follow-up on all 50 orientations](PLACEMENTS.md) · [Calculation](placements.py)

On [Duet Counterturn](README.md) move one unit of stored work between two contacts. Keep the two incoming signs and the reserve prices fixed. In this opening **the entire law of the probe records through cancellation stays the same**. The result holds even for trips where a sign leaves its starting home. The final law remains open.

## 1 · Substrate

Prepare the changed-price panel with a double at 0, vacancy at 1 and one spare half at 1. Begin with the other two halves absent. Make one more vacancy and double at the first and second ends of a chosen contact. All hands start in $e_4$. In the [preparation](source.py) condition on both signs at this extra contact approving a strict repair at setting zero with work answers 3 and phase tags 4. Each becomes a single with a spare half. The written edge holds one unit.

* At **7–16**, send those halves to 4 and 6.
* At **12–13**, first pay along 12–17–7 and 13–14–10–11–16. Then pay from 7 to 4 and 16 to 6.

Choose approvals throughout. Include an empty reserve request at the unused edge and empty requests along the unused routes. The two preparations have the same multiset of contacted pairs. The guided branches have positive probability, about 0.2864 and 0.2527 respectively. Their initial loads, histories and the written contact itself are distinguishable. At release both preparations match the original panel in every load and reserve. All hands point along $e_4$ up to phase. The extra cost relative to that panel is one stored work unit. The active signs have received no question. The prepared histories are inputs.

## 2a · Observer measurements and effective fields

After release take ordinary offers. Record the two signs' paths and the contact packets specified in the [method](METHOD.md), including answers from all participants, prices, outcomes, work and phase tags. The projection omits a direct reading of the writing itself. Only this projection is predicted to agree.

**Proof.** Neither written edge has an endpoint at 0, 1 or a neighbour of either. Couple the offers and draws on the two openings. Until a transfer uses that edge it cannot affect a load bill on another edge. At the written contact itself two singles keep their loads and take the same port turns. The link transporter acts only on a transfer. With at most two occupied unit edges the absolute face sum is at most two, so no five-edge face can release.

To verify these conditions inductively, subtract the old unit from the conserved balance. The spare reserve in halves plus twice the squared new writings remains three while both active signs survive. One new edge is affordable. A sign on excursion is one contact from home and cannot reach an endpoint of the old edge. Its opposite cannot meet it there because the graph has no triangles. The next transfer of a sign must unwind the new writing. A hold, refusal or payment can intervene. Returning is always affordable. Once back, another excursion or the final strict transfer can follow. At the final transfer the old edge remains distinct and the two edges leave every face stable. The same induction works against the original panel without the old unit.

The two systems therefore give the same conditional probability for each next projected report, including both last tags. This proves equality for arbitrary finite prefixes through settlement and hence for any statistic of the projected records. No precision increase on these reports can reveal the placement. In particular, the phase calibration cannot turn an absent response into a gravitational reading.

**Replay.** For each placement all 1,024 random releases of the changed-price panel reproduced the original projection byte for byte. The 305,455 bytes have SHA-256 9d4f1453ce3eb1a58ab1ee80d9799ff66f0d713a7bf55216bef212e5aacf7493. Shared draws verify the coupling. They supply no new independent samples.

### Sensitivity on a route

Place the written unit at **4–7** instead. Send the spare half at 7 via 16 to 6. This gives the same launch prices. On all three openings use an approved payment from 1 to 0 and move the double from 0 to 4. Ask for the move from 4 to 7, with both approving. At the first two placements both reserves are at the floor and the move fails. At the third it unwinds the earlier writing and succeeds. Each endpoint now reports seven halves. Return immediately on success, go back to 0 and cancel with 1 at setting zero.

The [instrument calculation](source.py) gives a conditional tag-4 probability at 1 of 0.97303 for the two refusals and 0.76078 for the extra round trip. These are branch probabilities on a guided control, with the earlier choices fixed. They are distinct from empirical tag frequencies. Direct contact can affect the probe. No result here excludes responses in sectors with enough reserve to reach the other edge, activate a face or carry a further signal.

## 2b · Observer comparison

For both laws let $q_i$ be the excess over one load, $D$ the oriented incidence matrix and $E$ the edge writings. Each load transfer obeys $\Delta q=D\Delta E$. A face adds a circulation. The [local inventory argument](../../openwave/radar/PARTITION.md) applies unchanged to the new turn. Assign $q_i^2+cq_i$ to a load and $E_e^2/2-cD_{ie}E_e$ to the endpoint share at $i$. Relative to zero offset each local inventory changes by the time-independent quantity $c(q_i-(DE)_i)$. All changes of work agree. Every reply probability and the new projector update depend on the same recorded prices and settings for all $c$.

In the nonnegative half-unit class, $c=-1/2,0,1/2$ give the pairs of sign prices $(1/2,3/2),(1,1),(3/2,1/2)$. In each case a cancellation on blank releases two units, pays one for the new writing and returns a half to each endpoint. Even the measured phase response leaves these conventions tied. Equal assignment would be an extra premise. An independent experiment sensitive to an individual energy with a calibrated origin would have to break the tie. A transition in work units alone cannot.

The varying local price, the absence of a remote response here and the work ambiguity are separate limits. Establishing gravity would require a source defined by measured quantities and an independently calibrated clock or trajectory response on the same domain. This experiment provides no such identification.
