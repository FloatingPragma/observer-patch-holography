# Which preparations agree on every later payment?

**2a and 2b · Bounded Level 202, seed 1486.** On 648 preparations, observers can distinguish exactly **220 classes** by comparing two local turn counts and the results of four jobs. Within each class they agree on every later payment comparison defined below, even when they use the results to choose their next intervention. Some can still distinguish their earlier histories. In a separate test, sixteen early issue counts predicted **1,944 bills** on continuing histories.

[Acquire](spend.py) · [Six jobs](jobs.json.gz) · [Later bills](spend.json.gz) · [Check the records and the finite implications](payment.py) · [Earlier comparison](THREE.md)

## Preparation and clocks

Use the [mixed openings](mixed.py) of the [earlier experiment](THREE.md). The only active workers are the eight listed below. Other payments go to the collector. H and F count a turn for each triple they issue. A and W form the chosen pair. N and L are the near and far relays. Here C is the other customer of L and Q is its partner.

| Pair | H | N | A | W | L | F | C | Q |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 21, 38 | 19 | 8 | 21 | 38 | 23 | 40 | 10 | 3 |
| 10, 3 | 40 | 23 | 10 | 3 | 8 | 19 | 21 | 38 |

Put one resident at each worker outside the pair and one at either A or W. Vary the starting doors at N, L, C and Q independently over three choices. Use both starting orders of the sponsors. Give H 600 grants and F 357, funding the second after the first has issued one triple. At the end of the intake that takes W to at least 51 receipts, choose the experiment. The laboratory stops ordinary service at that boundary. No time of arrival before booking or independent local signal of closure is assumed. The apparatus uses the ordinary registration with neither reporter among the eight workers.

## A finite equivalence for future comparisons

At this boundary compare H's and F's turn counts. Then ask N, W, C, A, L and Q, in that order, to pay three times each. After any refusal give that worker one grant and retry. Record **the number of grants needed and the destination of the first payment** at each worker. Each purchase continues the same history. All six workers participate in the test.

The six job reports alone give 88 groups. Adding the two turn counts gives 220. Keeping only **N, W, C and Q** of the six reports still gives all 220. Each of the six retained readings matters, even if both discarded reports are restored. The omission table compares just these two turn counts and six job reports. A and L pay no unit to Q, so skipping their jobs would also preserve the four retained reports.

| Omit just | H turns | F turns | N | W | C | A | L | Q |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Groups left | 154 | 154 | 207 | 215 | 177 | 220 | 220 | 186 |

**What can be predicted together?** Start immediately before the jobs. Retain H and F's turns and receipts, W's receipt count and the role correspondence in the table. From then on compare increments of local issue and receipt counts, the destinations by role of individual nonsponsor issues, and the grants and refusals on nonsponsor jobs. For each complete sponsor triple compare the three payments as a group. Compare incoming payments within one intake by multiplicity and payer role. Allow finite sequences of the following operations with adequate journal space and funding within the model's integer range.

* Give specified nonnegative grants.
* Continue ordinary alternating service from the next lane, with full sponsor triples. Stop before a sponsor would be unable to complete a triple.
* Between services ask nonsponsors for individual payments, recording refusal or success and allowing grants on refusal. Each successful payment is delivered before the next request.

Choose later operations using only these comparisons, with the same policy in corresponding roles. A single history takes just one course of action. The agreement is about predictions for each choice.

**Why the test is complete.** The [checker](payment.py) matches the six jobs to the signed prefixes of all three continuations at W. Each triple pays every working neighbour once. N, W and C receive nothing before their jobs. A, L and Q each receive twice before theirs. The final three bills are all one. If $p$ grants were needed and $d$ payments arrived before a worker's job, its opening holding at the decision was $4-p-d$. This follows because every bill is positive, a refusal occurs at one resident, and the last retry leaves one resident. The first destination identifies the next cyclic list of three destinations in corresponding roles. Each of these workers has three distinct destinations.

The checker independently follows issues, grants and receipts up to the decision. It verifies in **both directions** that the 220 reports identify exactly the following data on this menu.

* All eight holdings and the six nonsponsor lists starting at their next doors.
* H and F's cumulative issues and receipts and W's receipts.

This step matters because the sponsor receipts and W's precise count are absent from the job reports. The equality is checked over the stated preparations. It need not hold for other openings.

The next ordinary service is on F's lane in every case. Equal data give equal answers to each nonsponsor request, and equal grants preserve equal holdings. In ordinary service each worker issues up to three payments while retaining one resident. Each sponsor pays its relay once and the collector twice. Thus the next issues, arrivals and updated data agree under the stated comparisons. Induction proves agreement for every allowed continuation. Conversely the turn counts and the six jobs are allowed comparisons, so distinct groups can be separated. This proves both directions without recovering a unique preparation.

**Two comparisons outside the claim.** Write starting doors in order 19, 8, 21, 38, 23, 10, 3, 40. Take A occupied and H first. On pair 21, 38 compare `20020010` with `22020000`. Both have turn counts 70 and 69 and agree in all six jobs. Yet N and Q can read their earlier receipt counts as $(102,50)$ and $(103,51)$ respectively. The second opening also agrees on this test with `20202120` on pair 10, 3. If H could be asked for just one payment at the decision, it would pay N on the former and the collector on the latter. Only complete sponsor triples are covered. The proof leaves prior records, carried marks and the order within an intake available as additional ways to distinguish histories.

## A later purchase on one history

Instead of taking the six jobs, give W either 1, 5 or 9 grants at the decision. At F's 70th receipt let $I$ be F's issue count and give F $I-408$ grants. At F's 71st receipt stop ordinary service. Ask F for fifteen consecutive payments, paying one grant only on refusal. Compare the total bill. This final instrument sees full triples of destinations in aggregate and can charge for individual refusals. It uses a separate argument below because the requests at F go beyond the comparison just proved.

| Grants at W | Bill 0 | Bill 1 | Bill 4 | Total |
|---|---:|---:|---:|---:|
| 1 | 146 | 392 | 110 | 648 |
| 5 | 124 | 384 | 140 | 648 |
| 9 | 176 | 370 | 102 | 648 |

**Measured premise and implication.** Let $j=I/3$. The records put $136\le j\le142$. Immediately before the triple preceding the 70th return, F has received 69 payments. For each previous turn the required funding increases by at least two, since the relay can pay F at most once per turn. Therefore $3\cdot142-69=357$ suffices for every full triple through that return and is necessary to preserve them all. On `20021120` with 21 occupied, 19 first and one grant at 38, lowering the budget to 356 gives **425 issues instead of 426** at the same receipt number. The control stops there.

By [the finite book balance](../../../../../Lean/ObserverPatchHolography/PayRule/RegionBalance.lean#L342) on the singleton F, each legal payment out costs one, each receipt adds one and each grant adds one. No issue returns directly to F. The [replay](payment.py) checks the allowed payments and every signed page directly. After the refill F can spend

$$
357+70-I+(I-408)=19
$$

above its resident. Let $n$ count F's triples between receipts 70 and 71. The signed records give $n=1,2,3$. Thus $20-3n$ units are spendable at receipt 71. Without intervening receipts the last fifteen requests cost $\max(0,3n-5)$ grants, respectively **0, 1, 4**. This also proves that any number of requests at F with this stopping rule has the same bill within a class when only the cost is compared. The [native purchases](spend.json.gz) check each refusal directly. With five grants, the earlier eight readings from [three observers](THREE.md) also predict the bill on matched preparations. Those readings use two earlier registrations. The sixteen issue counts below are available directly on each new history. A bill of one occurs exactly on the earlier eight-start preparations.

## What was knowable before W's grant?

At each listed receipt, keep just the cumulative number of payments that reader had issued. No carried mark, payer identity, first sponsor or common clock enters the selection.

| Reader | Receipt numbers |
|---|---|
| H | 1, 2, 3 |
| A | 3, 4 |
| L | 3, 4, 5, 8 |
| F | 1 |
| C | 2, 3, 6 |
| Q | 3, 4, 5 |

Use the earlier [source](source.json.gz) and [remaining](others.json.gz) records at threshold 48 on pair 21, 38 with ordinary priority. The 324 openings give 316 different lists of sixteen readings. For each opening calculate the decision at 51 and the three bills by the payment rule. Every list determines one of the 220 groups and one answer for each grant. The list first selects the forecast. The new preparation labels are used separately to check the replay.

The [new records](spend.json.gz) change the sponsor doors, mix intake priorities and include both arms. Every forecast of the refill and bill agrees. The 648 sets of three bills give 15 different triples. In particular `22021020` and `22022020`, with 21 occupied and 19 first, agree on the earlier eight readings yet give $(1,4,1)$ and $(1,4,0)$. Of the 255 earlier groups, 1, 0 and 9 respectively have competing bills for 1, 5 and 9 grants.

**Why sixteen?** Allow a fixed selection from the first eight receipt counts at each of the eight workers. The complete 64 entries give 322 lists. For each pair of lists with different triples take the positions where they differ. A selection suffices exactly when it intersects every such set. There are 42,122 distinct sets and 537 remain after removing supersets. The [finite search](payment.py) takes one remaining set and branches over each of its members, removing all sets hit by that choice. No branch with fifteen choices succeeds. Nor can five workers suffice with all eight counts each. The displayed selection attains both bounds. For an amount fixed in advance at 1, 5 or 9 the minima are 14, 15 and 15 respectively. Adaptive questions or different instruments could have other minima.

**Causal check.** Follow local order and match each outgoing payment to the incoming entry. A path from every one of the 64 candidates has reached W by its 16th receipt in every case. These paths give a possible order for comparison. The calculation pools the records afterwards. It does not demonstrate that W has received their contents or can identify intake closure unaided.

## Scope and replay

These prices measure purchasing power under the specified drive. Their conversion to physical energy, clock duration and gravitational response is open. The finite equivalence concerns the stated payment tests. It supplies no equivalence yet for quantum probabilities or for a reconstructed geometry.

Run `python3 -IBS payment.py` here to check the two archives and the proofs. With the native model environment run `python3 -IB spend.py` to repeat the purchases in both traversal orders. The jobs and the later purchases are independent preparations. No history is reversed or restored during a purchase.
