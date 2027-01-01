# How the comparisons are inferred

**2a and 2b · Finite implications on the [two return streams](README.md).** The [opening](PLAN.md) was chosen after a search for neighbours with two different input counts. Width five is part of the apparatus. The two placements are on one bounded Level 202 collar. The [audit](read.py) reconstructs each payment through settlement before accepting the result.

## Why one calibration works here

P, H and D start with 321 units each. Even without income they can each pay all three doors on their first 106 visits. Locally P’s three issues separate successive receipt groups. Each includes exactly one H payment. On the other side H receives one P payment on each such exchange. The local ordinals follow from these records and the saturated turns. No common elapsed time per visit is inferred.

Use one branch with middle station A and leaf B. Let n be the number of payments arriving from outside the branch per group. The two cases have n = 1 and 2. If the two hands and the two stocks repeat after k groups, A must have made $3a$ payments and B must have made $3b$. Each full turn sends one payment across their link. Thus
$$
3a=nk+b,\qquad 3b=a,\qquad nk=8b .
$$
The smallest possible repeat is eight groups with one input and four with two. The balances give three returns to P and three deliveries to the leaf in each minimal repeat. These are necessary conditions. Attainment and the fundamental period of what P **hears** need separate checks. The forecast below and the two observed words supply them. The word lengths cannot be shortened since three ones are coprime to both lengths.

### Phase response

Here is a useful way to predict the effect of funding without computing the entire train. Assign weight 1 to an extra unit at A and 3 at B. Add the following contribution for every paid door from door zero up to the current hand, excluding the current hand.

* At A add 1, subtracting 3 if the door pays B.
* At B add 3, subtracting 1 if the door pays A.

Work modulo eight. A full turn contributes zero at A and eight at B. Each issue together with its receipt preserves the total of these door contributions and the weighted excess holdings inside the pair, except for external inputs. This follows by subtracting the weight of the unit spent and adding the weight at its destination inside the pair, zero for an exit. A new external input at A advances the sum by one. The formula is a balance identity for the signed payments.

For F and Y a normal group advances it by two. A grant of two units at F advances it by two more, one group of phase. At Y it advances it by six more, three groups. This identity alone would allow different observations at the same sum. The [local forecast](read.py) checks the actual response. Starting at the specified hands, B uses up to three available excess units, then A uses up to three including the n inputs and any reply. Unspent excess stays with its owner. The next door follows the actual issues. These orders follow from the two lanes and the saturated donors on these edges. The forecast returns every presence bit at P through contact 88, transient included.

## Travel

Use the H marks registered at the leaf and the leaf marks registered at H. Index by the matched direct P contacts. On group j, P carries H’s earlier mark from group j−1 to the middle. When the middle pays the leaf in that group, the delivered H mark therefore includes P contacts through j−1. The first group has no prior H mark. The alternate route via D cannot arrive earlier. Only the middle can bring news to the leaf. The reader checks the actual credit ordinals, including extra H receipts from other neighbours.

When a leaf forwards its receipt to the middle on the next opportunity, the middle can send the news back to P in that same exchange. On F the two external inputs and that return pay all three doors. On S there are two issues when X returns. Immediately before this X return, S paid X with a single issue. A preceding return from X would require two consecutive X issues to pay S, which its three doors forbid. The next two S doors therefore include P. P forwards the new mark to H in group j+2. This gives $(j+2)-(j-1)=3$ P contacts for the reported mark in the scored regime. Leaf receipts paid into the collector need not be reported individually. The comparison uses the latest leaf credit actually reported.

For the middle’s full prediction retain the last leaf credit that crossed back, update P’s copy whenever that middle pays P, and report P’s copy at H in the next group. Check every direct H reading through group 88, including the start. In the scored interval verify that the first appearance of each new leaf mark at H really is from P. The native records include all other routes. H need only count its own P receipts between the earlier H credit identified by the leaf and the new receipt. Copies with different peer registration give the same underlying payments.

## Work

Let $B_P$ and $B_D$ be the respective **increases** in fresh grants needed to complete 360 jobs between two bids m groups apart. Each required grant arrives only when the payer has just one unit left. Both finish at one with their doors restored. This bill is minimal for the fixed job and closed payees since every further issuance requires a unit and no payee pays back. At P the 360 jobs include 120 to each of S, H and F. D likewise pays its three neighbours. The copies are discarded so these purchases cannot change the timed records.

In the original histories, both P and D issue $3m$ payments. H supplies P with m. Let E be the number reaching D through its two exterior contacts, counted on D’s book. The price reader takes only the bill strings and this aggregate. Balance gives

$$
R_S(P)+R_F(P)=2m-B_P,\qquad R_F(D)=3m-B_D-E.
$$

A complete turn of F pays P and D once each. The predicted F door returns to its starting position between groups 24 and 88 in all six cases, so $R_F(P)=R_F(D)$ over the whole window. The check compares both inferred amounts with the withheld contacts. Agreement is at the level of totals. In **32 of 64** individual groups the two fast arrivals at P and D differ.

| P | $B_P$ | $B_D$ | E | Slow at P | Fast at P |
|---|---:|---:|---:|---:|---:|
| 662994 | 56 | 64 | 80 | 24 | 48 |
| 1728332 | 56 | 63 | 81 | 24 | 48 |

The [follow-up](PLAN.md#follow-up-after-reading-the-long-endpoint-bills) tests the incomplete-turn correction. Add the excess of P doors over D doors on the residual arc of F’s hand, determined by the two predicted hand positions. The first ordinary release through group 87 has 47 fast returns at D but 48 at P since group 24. Omitting the correction would report 25 slow payments instead of 24. The shorter windows use this additional phase information. The 64-contact comparison needs no numerical correction.

The physical quantities established here are the frequency of a local return pattern, the elapsed count for a returned message and the fresh grants another task can save. The comparisons share one preparation and count convention. No mode energy or generator is inferred from the price of a payment.
