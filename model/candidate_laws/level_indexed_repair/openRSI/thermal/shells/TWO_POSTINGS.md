# Two postings at 4437 predict both intervals

**2a and 2b.** Read postings 7 and 8 at 4437 after launch. Ignore every marker bit. These two entries predict how many pilot payments separate the selected arrivals **at each of 4224 and 4228**. Both entries precede both selected first sends by chains of signed payments. Three earlier postings suffice for all four arrival dates.

[Measured returns](LISTENER.md) · [Native archive](listener.json.bz2) · [Exact proof and replay](two_postings.py)

Use the same preparation as in LISTENER. On bounded Level 202, seed 1477, placement 474962, stock one except for the 265 vacancies, settle the low purchases and the twenty common units. Fill any subset of the 59 remaining vacancies with one unit each. Launch from 4025 with at least 28 units, with no further grants. The archive covers the eight choices at A = 4230, B = 4646 and C = 4650, budgets 60 and 72 and both receipt priorities and service traversals. The extension to all $2^{59}$ subsets and the budget bound are finite deductions.

Count postings from one. A positive entry means a receipt from the named contact, a negative entry an issue to it. At 4224 date the first payment from 4433 carrying bit 8, then the first carrying bit 16. At 4228 use 4437. Each date is the ordinal of the payment from 4025 in that intake, closed by a following issue. Dates may coincide.

| Postings 7 and 8 at 4437, either order | Interval at 4224 | Interval at 4228 |
|---|---:|---:|
| +4228 and +4646 | 4 | 9 |
| +4228 and −4228 | 4 | 3 |
| +4650 and −4228 | 5 | 4 |
| −4650 and −4228 | 0 | 0 |

No pilot or listener book, grant record or launch label enters this rule. The paid pilot is present in the experiment. We found the rule after examining the original records. Its numbers can also be computed entirely from the service rule below.

## Predict the reversal at 4433

At 4646 read only the direction of posting 6. If incoming, 4433's first issue to 4642 after posting 10 precedes its first receipt from 4642. If outgoing, that receipt comes first. The reading at 4646 is in the signed past of the earlier of these events in every case. The incoming case gives dates 9 and 14 at 4224. In the outgoing case they are 11 and 11 if posting 4 at 4646 is outgoing too, and 10 and 14 otherwise. This predicts the [change of order](LISTENER.md#the-same-cost-and-a-different-order) without inspecting the two interchanged entries.

## Four dates from three fixed postings

Use $a$ for posting 3 at 4027, $x$ for posting 8 at 4433, $y$ for posting 7 at 4437. Again discard all label bits.

* If $y=+4650$, predict 9 and 14 at 4224, 10 and 14 at 4228.
* If $y=-4650$, predict 11 twice at 4224. Count how many of $a=+4230$ and $x>0$ hold. For zero, one or two true conditions respectively predict 11, 14 or 13 twice at 4228.
* Otherwise predict 10 and 14 at 4224. At 4228 predict 11 and 14 for $a=+4230$ and 9 and 18 otherwise.

To check precedence start immediately before each selected first issue at 4433 and 4437. Trace earlier local entries and the sending issue of each matched receipt, omitting 4025 altogether. The three inputs lie in both pasts. The two-entry interval rule works even when the trace omits 4224 and 4228 as well. The edges certify order. No additional forecast message was sent.

**How few postings?** Require fixed choices of observer and posting number outside the two listeners and 4025. Require each posting to be in both strict pasts traced without 4025, on every load. On the eight original loads each priority has 69 eligible postings. Even allowing the label bits, no single posting gives both intervals under ordinary priority. Under reversed priority no pair among the 69 gives all four dates. The reader checks every candidate for conflicting outcomes on equal inputs. Thus two and three are sharp for rules required to work under both priorities. Under reversed priority alone posting 7 at 4437 already gives the intervals. These lower bounds concern fixed postings, excluding adaptive choices, combined statistics and extra information.

## Which order reverses at either priority?

On blank and A alone take each listener's **first outgoing payment with bit 8**. The following paths use local order within a book and matched issues and receipts across books. Each number after a worker is its posting ordinal.

| Load | First listener | At 4025 | Second listener |
|---|---|---|---|
| Blank | 4228, 24 then 25 | 39 then 42 | 4224, 24 then 26 |
| A | 4224, 26 then 27 | 44 then 45 | 4228, 29 then 32 |

On A at reversed priority replace 44 by 43 and 29 by 31. The first marked issues are therefore ordered oppositely without any timing calibration. For the selected **receipts** the same two directions hold at ordinary priority. With reversed priority neither direction is in their recorded order.

Both later issues have a marked payment through 4025 in their past. They also have a marked payment from the specified neighbour whose own marked ancestry excludes 4025. The first marked issue on the early side has no marked predecessor at 4025. This is evidence for ordering the actions. It leaves room for feedback, relaying and handling delays. It does not by itself order two independent wavefronts.

## Why the finite check covers every load

Number successive half-services from 1 at the first launch issue. This indexes service order only. Initially suppose 4025 can always pay a full trio. Each other worker receives at most three payments in an intake and spends them at the next opportunity, except that an unfilled worker keeps one payment on its first nonempty intake. Thus its cumulative number issued at each opportunity is its cumulative receipts less that possible one. Its destinations follow a fixed cyclic list. Extending any prefix of that list never decreases the count to any neighbour. Induction shows that filling all vacancies gives the earliest possible first receipt at each worker.

Start with six variable vacancies A, B, C, 4232, 4640 and 4652. A change at any other vacancy v can first affect a contact at worker u no earlier than v's first receipt on the fully loaded trial plus their graph distance. Before receiving, v makes no payment. Each further transfer requires another half-service. This bound also applies to changes propagated by copies of labels. The least bounds over the other vacancies that receive by 36 occur at 4654.

| Worker | 4433 | 4437 | 4646 | 4027 | 4224 | 4228 | 4025 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Earliest possible influence | 38 | 36 | 37 | 36 | 39 | 37 | 38 |

The last selected send is by 35, with the corresponding intake closed by 36 at a listener. No outside change can enter a predecessor path to a selected send without also reaching its sender by then. It suffices to enumerate 64 cases. The last three of the six vacancies change none of the four dates. The reader also checks that muting bit 16 leaves the surviving dates and the first marked issue comparisons intact.

**Budget.** Through 18 full trios at 4025, take the largest cumulative number of issues minus preceding receipts. The retained unit is already present. The maximum is 28 on 48 of the reduced cases and 27 on 16. Thus a grant of 28 pays every trio used in the proof. Fewer cannot guarantee all 18 full trios. No lower bound on the budget for an individual observation is implied.

Run **python3 -IBS two_postings.py**. This reconstructs the native words and checks the shorter service calculation against their prefixes. The counts are observer readings. A conversion to elapsed proper time remains a calibration.
