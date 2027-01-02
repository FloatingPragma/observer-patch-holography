# What the two dials on each payment predict at 4720

**2a and 2b · [Three clocks](../../../openwave/anchor_test/full_opening/exits/rhythm/second_choice/THREE_CLOCKS.md).** Observer 3892 can tell from its first payer which of two different interval predictions applies at 4720. The complete signed books and delivered packets within three contacts of 4720 agree between the two releases. The comparison uses the registered sector readings of workers on the route. The conversion from exchanges to duration remains a hypothesis.

[Exact replay](sector_pairs.py) · [Chains](COMMON_RATES.md) · [Signed records](RELAY_PAIR.md) · [Sector rule](../../../RULE.md)

## The comparison

Use bounded Level 202, opening 1477, placement zero and stock one. Clear 8192 each at 732 and 2124 together. Give one grant on each fresh copy. At B = 4720 take P between credits 332 and 333 and Q between 333 and 335.

| Release | Payer to 3892 at credit 509 | Predicted Q/P |
|---|---|---|
| 3142 | 3697 | Between 1/3 and 11/15 |
| 3699 | 3699 | Greater than 5/4 |

The qualifying payment precedes B's first new receipt in both cases. Observer 3892 is four contacts from B. Of the workers, 48 have different local inputs, none closer to B. Even 5170 agrees across releases. This includes grant status, every signed posting and each incoming packet before discard, with each priority checked separately. A reader confined to the matching inputs, with no launch label or external timing signal, therefore gives the same law on the two trials. It cannot always predict these opposite signs. Access to 3892's book suffices for this pair. The comparison does not deliver that book to B during the trial.

## One reading per actual exchange

On these single grants each working receipt is followed by the recipient's issue, which leads to the next receipt or collection. Label each receipt by the receiving worker's **own credit modulo three**, including earlier credits through clearance. The initial grant only causes an issue. It adds no credit. For two successive working receipts count the ordered pair $(i,j)$ of their labels. Thus each step runs from a worker's receipt through its issue to its payee's receipt. Include handling and transfer together. Compare books after the trial.

In row order $i=0,1,2$ and column order $j=0,1,2$, the counts are

$$
 P_{3142}:\begin{pmatrix}15&13&19\\15&16&12\\18&14&20\end{pmatrix},
 \quad P_{3699}:\begin{pmatrix}4&4&3\\5&2&2\\3&3&6\end{pmatrix},
 \quad Q_{\rm both}:\begin{pmatrix}5&8&12\\11&7&6\\8&9&8\end{pmatrix}.
$$

Assume each occurrence of a pair contributes the same positive amount to B's elapsed interval on that release, additively. No equality between releases is needed. Each Q/P is a positive weighted average of the nine entrywise ratios, giving the strict bounds in the table. Even 11% independent relative error per interval leaves Q below P on 3142 and above P on 3699. On 3142 the [third binary mean](SPLIT_SCAN.md) would lie less than $11/26$ of the way across its contrast, versus more than $5/9$ on 3699. If prices are common up to a new gain per release, the ratio of P/Q on 3142 to P/Q on 3699 exceeds three, by comparing the P matrices alone.

The counts use credit ordinals and matched original payments. Changing worker names or door charts while preserving those records changes no pair. A common permutation of sector names permutes rows and columns together. Use the same permutation on any price table. Local changes of notation must be translated back to the recorded ordinals. Independent shifts of which credit counts as sector zero would change the calibration.

### Other prices on the same exchanges

The signs survive three other ways of counting. Use positive prices for each class in any line of this table. The replay reads each issue and receipt from the native signed postings, under both priorities.

| Action priced at each step | Classes | Q/P on 3142 | Q/P on 3699 |
|---|---:|---:|---:|
| Sender's receipt slot and outgoing door | 9 | below 5/7 | above 5/3 |
| Sender's door and destination receipt slot | 9 | below 9/14 | above 7/4 |
| Outgoing side minus incoming side in the sender's cyclic side order | 3 | below 2/3 | above 7/5 |

Again compare counts componentwise. Any sum of contributions from these tables and the sector pairs preserves the two predicted signs. The first two tables use the posted alphabet. The last uses a turn, invariant under a cyclic renumbering chosen independently at every station. Coarsening to immediate return versus continuing also works. A price depending jointly on several features can fail the test below. The calibration and sharp-clock results that follow concern sector pairs alone.

### A second observer tests the same price families

Use the [21 matching histories at 4300](FIRST_RESPONSE.md) with the full delivered inputs of release 3892. On 4300's dial take U from credit 371 to 373 and T from 373 to 374. Ask 4511 at which credit it first received from 4300 after launch. The answer 317 occurs on five releases and 319 on sixteen. Each line below prices the same actions as at 4720, allowing new positive prices for each launch. The bounds are strict, by componentwise comparison on both priorities.

| Price by | T/U on 317 | T/U on 319 |
|---|---:|---:|
| Ordered sector pair | below 5 | above 7 |
| Receipt slot and outgoing door | below 13/4 | above 8 |
| Door and destination slot | below 15/4 | above 9 |
| Cyclic turn | below 3 | above 19/2 |

Thus all 80 cross-group comparisons agree, including 3142 versus 4093. For sums of contributions, the [third mean](SPLIT_SCAN.md) would lie below $5/6$ or above $7/8$ of the contrast. The threshold $41/48$ leaves a margin of $1/48$. There is no measured scan in these archives.

The stronger cutoff $T/U=17/5$ requires care even for sector pairs alone. On 3142 the coefficients of $5T-17U$ have positive sum 48, all on the diagonal, and negative sum $-238$. On the other four low cases every coefficient is negative. Thus the exact guarantee of a strict split at that cutoff for **all** positive sector prices with contrast at most H holds for $H<119/24$. At equality charge the diagonal H and all other cells one to tie on 3142. Above it the same assignment can exceed the cutoff. These contrast statements do not require sharp sectors.

## A calibration on other releases

Write $D_h(i,j)$ for B's interval from credit i to credit j on release h. With one fixed set of prices and one unit across releases,

$$
\begin{aligned}
 P_{3142}={}&D_{3508}(331,333)+D_{4509}(331,336)\\
 &-D_{4298}(331,333)-D_{5632}(331,332),\\
 Q_{3142}={}&D_{3508}(333,335).
\end{aligned}
$$

These identities hold separately in every cell of the nine counts. The two subtracted counts sum to at most $3/4$ of the target count in each cell. Thus independent relative errors at most $e$ on the calibrations cost at most $5e/2$ relative error on P and $e$ on Q. The four calibration releases lie outside the eleven of the paid test. We found these identities after examining the counts. They are predictions for an independent clock reading still to be taken.

## A counter and a clock hypothesis

For a concrete counter add the least **strictly positive** number of sector advances taking i to j, counting three on equality. This gives P = 292 and Q = 146 on 3142. It is computable by comparing the actual dials. It chooses how to count unseen turns.

Now require a [free three-level clock](MISSED_TURNS.md#from-certain-sector-readings-to-integer-constraints) at B giving the observed sectors with certainty. Keep one generator, detector and positive price table across releases. Start on the first new receipt in each trial. In thirds of the shortest return period every B gap must have the same residue $b=1$ or $2$ modulo three. A step may take a nonintegral time in those units.

**Nine gaps suffice to determine the possible prices modulo one period.** Number gaps starting at one for credit 330 to 331. Use gaps 1–5 on 3508, 2–4 on 4509 and 2 on 4298. Their count matrix has determinant of absolute value two. Every gap has even length since payments switch register lanes. The integer span of these nine vectors is therefore the entire lattice of integer vectors of even total, which has index two.

The prices $b(j-i)$ already give residue b over each gap by telescoping. Subtract them from the proposed prices. The residual has dot product zero modulo three with this entire lattice. Differences of coordinate vectors show that all residuals agree modulo three. Twice a coordinate vector shows that this common residue is zero or $3/2$. Hence exactly

$$
 t_{ij}=b(j-i)+3c/2+3n_{ij}>0,\qquad
 c\in\{0,1\},\quad n_{ij}\in\mathbb Z.
$$

Conversely these prices satisfy all 1,182 consecutive B gaps on the 520 releases. An equally spaced Fourier clock realizes the sector stops with the corresponding orientation. The same telescoping and parity argument works between successive receipts of any one station. No common phase between distinct stations is needed. With fewer than nine fixed gaps a small nonzero real perturbation in their null space preserves positivity and their readings while changing at least one of the nine calibration gaps.

Taking the smallest positive entry in each cell gives the simultaneous minima on 3142.

| $b$ | $c$ | P | Q |
|---|---|---:|---:|
| 1 | 0 | 292 | 146 |
| 1 | 1 | 208 | 101 |
| 2 | 0 | 287 | 136 |
| 2 | 1 | 218 | 121 |

The first line is the counter above. With the [published four-interval rule](../../../openwave/anchor_test/full_opening/exits/rhythm/second_choice/THREE_CLOCKS.md#what-to-read) it predicts both actual paid answers on all eleven matched releases, then 26 of 32 others at ordinary priority and 27 at reversed priority. On 3323 it predicts 10 where the purchases give 00. The second line reproduces all the same sharp sectors, yet predicts only seven of eleven and 25 or 24 of the other 32 respectively. These are retrospective comparisons. The rule was selected using the eleven outcomes. They do not independently establish an elapsed time.

[How much can any table improve this?](PRICE_LIMIT.md) One fixed table gives 40 complete pairs in 43 on ordinary priority and 41 on reversed. These are the exact limits. The early answer on 3508 alone bounds the final share of credits 330–335 on 4947.

## Two controls

**Price one extra fact.** At the sending worker ask whether its next issue goes straight back to its payer. For sector pair $(2,1)$ this happens once during P and three times during Q on 3142. Add 75 units for exactly these returns to the first counter. P and Q become 367 and 371. All sharp sectors survive since the increment is 25 full periods. The sign bound requires that this additional information cannot independently price a step.

**Can the same intervals also be radial?** On just 3508, 4726 and 4947 use the 17 successive B gaps. Their sector count matrix has rank 9, the matrix of B's 101 [radial ball counts](COMMON_RATES.md) has rank 6 and the two matrices placed side by side have rank 14. The intersection of the two column spaces has dimension one. Each contains the total number of steps, by constant prices or by counting every worker. Thus any common duration vector must count steps at a single constant price. The first two gaps on 3508 have lengths 10 and 30. A sharp clock would need both durations congruent to b, impossible since the second is three times the first. This exclusion concerns common elapsed readings at B with fixed prices for each description. It does not require a radial profile at any other station.

Run **python3 -IBS sector_pairs.py**. No new grants or measurement channels were installed.
