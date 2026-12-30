# Which clock measures the travel of a new message?

**An equal period at 1950 and R fails if both apparatuses share the proposed travel and relay-delay calibration.** On a long guide 1950 counts 24 intervals. In a second experiment R and B receive a request and its reply. The five first deliveries restrict the guide period to **less than 0.96623 R periods** on either window. Pricing the next new bit too tightens the bound to **0.82890**, using R alone. These bounds test a physical assumption about passage and waiting. A direct comparison of proper time remains open. [Source and guide records](../README.md)

**The joined apparatus selects a mean rate.** When 1950 can send a paid acknowledgement, the same two received clocks can be compared directly. About two 1950 marks separate successive R marks on average, with a finite bound that survives arbitrary reporting delays. [Received clock comparison and withheld single-return tests](RECEIVED.md)

## What the observers count

R (62742) and B (62832) count receipts from F (62737). Requiring a common uniform rate and offset across the settled preparations bounds their period ratio to 301/302 < b < 303/302. W (63119) instead counts payments from 63112 and transfers its clock setting with R to 54 fresh trains. At the original stations, changing only B's payer to 62839 works on both priced flights. Held preparations require more than 69/68 R periods per B period in one case and fewer than 239/236 in another. Even a separate clock origin for each trial cannot reconcile the two readings. [R and B](../../../../../../../../../../../../collective_current/phase_transport/radiated_phase/crest_clocks/third/on_ticket/outside/README.md) · [R and W](../../../../../../../../../../../../collective_current/phase_transport/radiated_phase/crest_clocks/third/on_ticket/outside/PAIR.md) · [Changing B’s payer](PAYERS.md)

1950 counts payments from 1945. The guide through 189 has 48 transfers and 47 waits from receipt to next issue. Its 24 recorded intervals put elapsed time strictly between 23r and 25r, where r is the period at 1950 in R periods. The work lengths come from independent 96-grant reciprocal purchases on each apparatus. The guide hypothesis assigns exact travel time g times each length. On the train this is a lower bound. The hypothesis assigns the same mean s to the five train waits and the 47 guide waits. Individual waits may differ.

## One measured contact, two different waits

On two guides, 1940 and 2035 receive 36 marks each from the same respective payers. Their mutual contact has squared work length **95/144** on both guides. Through 1603 their two issues straddle mark 4 on the two clocks. Through 189 their two receipts straddle mark 3 in the opposite order. If their relative clock phase and this contact's travel time transfer, 2035's wait on the first guide must exceed 1940's wait on the second. This predicts the sign of a difference between two local waits for any common clock period and any launch dates. It rules out a single constant waiting time across those preparations. [Four observer comparisons](GUIDE_OFFSETS.md)

## Eliminating the clock phase

Let ℓ₁ through ℓ₅ be the lengths of the five serial deliveries on the train. R₈ marks the first receipt at R entry 46. R₉ and R₁₀ are entries 50 and 58. B₇ precedes the issue of the request. B₉ marks the last priced arrival at B entry 54. B issues at 55 and returns to F before F next pays R. Entries start at one. The reader matches each payment by its directed ordinal.

* Travel on legs 2–5 and all five waits fits between R₈ and R₁₀. Thus g(ℓ₂ + ℓ₃ + ℓ₄ + ℓ₅) + 5s < 2.
* Leg 1 fits between B₇ and R₈. Legs 4 and 5 fit between R₉ and B₉. Adding cancels the relative phase and gives g(ℓ₁ + ℓ₄ + ℓ₅) < 2b − 1.
* For guide length L the premise requires 23r < gL + 47s. Substitution with outward-rounded length bounds gives r < 0.965870 and r < 0.966227 on the two windows.

**One-clock check.** F writes a new request after entry 57. F59 → R58 delivers it to R for the first time, on the payment counted as R₁₀. If it obeys the same transit floor, legs 4, 5 and this sixth leg fit between R₉ and R₁₀. Legs 2–6 and the original five waits fit between R₈ and R₁₀. The respective upper limits on r are 0.828543 and 0.828898. This comparison needs only R's uniform period. [Matched receipts and rational bounds](bound.py)

## What fits the complete books?

The train reader joins 17 labelled books to 51 wider books, with eleven identical books in common. It dates all 93,088 and 96,482 entries on the two panels. Each of the 37 first deliveries with measured lengths inside the labelled panel gets the proposed transit floor. The guide reader checks 137,024 entries on 16 guides, including 36 marks on each route receiver's clock. The two assignments below use the same R and B rates and phase across both train windows. Each works at g = 1/200 and at g = 1/400. For these examples the guide clocks can set their phases separately in each preparation.

| Period at 1950 in R units | Mean of five train waits | Wait at every guide relay | Separation of F's first two issues to R in the assigned dates |
|---:|---:|---:|---:|
| 1/2 | 1/4 | 1/4 | 1 R period |
| 3/4 | 3/8 | 3/8 | 1½ R periods |

The two separations are possible dates of the same pair of issues. R receives the transfers exactly one R period apart in both cases. An independent measurement of their passage times could distinguish these assignments. As a sensitivity control set r = 1 and retain any four of the five waits. Each possible omission gives a complete dating with mean 0.49 on the four and on the guide. Restoring the missing interval rules out equal periods under the common-mean hypothesis. [Train certificates](train.py) · [Guide certificates](guide.py) · [Comparison design](PLAN.md)

**One clock setting across all guides.** When individual waits can differ, all 61 receiver–payer clock offsets can stay fixed across preparations. The mean wait can remain half a guide period on every route. At g = 1/200 in R units, both r = 1/2 and r = 3/4 still fit the guides and the train. Thus resetting clock phases was unnecessary. The records distinguish longer and shorter waits and still admit both clock conversions. [Exact guide and train comparison](GUIDE_OFFSETS.md) · [Check the transferable settings](guide_means.py) · [Replay the four observer comparisons](https://ldc.floatingpragma.ai/?view=openwave&experiment=shared-guide-clock-phases)

Run `python3 -IBS bound.py`, `python3 -IBS train.py`, `python3 -IBS guide.py` and `python3 -IBS payers.py` here. The books describe bounded Level 202 preparations of level-indexed repair v0.1.

A closed comparison of eleven guide segments limits the transit conversion that can transfer between launches. More than 17.66% of a separate 48-leg trip then elapses at the relays. An offset-reset control fits the same records. [Transit and local service](RELAY_SHARE.md)
