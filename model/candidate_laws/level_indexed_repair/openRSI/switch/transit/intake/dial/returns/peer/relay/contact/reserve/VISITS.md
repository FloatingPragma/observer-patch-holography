# Why two units expose the extra visit

**2a and 2b · bounded Level 202 · q97 · seed 1477.** A station that receives a two-unit grant at its own intake close can distinguish one visit from two by counting its outgoing payments. Three issues indicate one visit in the ordinary experiment. Four or five indicate two. The result below proves when this works despite changes to the order of incoming payments. On the five tested menus the reading also determines the increase of the longest matched payment chain.

[Paired experiment](README.md) · [Earlier controls](TRANSFER.md) · [New responses](follow.json.gz) · [Acquisition](follow.py) · [Proof checks](visits.py)

## The ordinary records to check

Take a settled opening, one purchase and the [alternating service rule](../../../../../../../../../../SPEC.md#opening-and-service). Keep the graph, hands, priorities and all later operations fixed. The only added funding is the test grant to the reader. There is no later feedback from the records.

On the ordinary copy let $u$ be the reader at a specified intake close. It has at least one resident unit. Write $q$ for the number of issues before its next intake and $m$ for the number of distinct payers of that intake. Require $1\le q\le3$ and exactly one receipt from each of those payers in the intake. Suppose the period from close to close contains either one or two visits at which $u$ could issue. A visit can be silent. In the two-visit case require

$$
m>3-q .
$$

If there are two visits and $q=1$, also require that the two additional outgoing doors to be used at the first visit each lead to a different working neighbour with the following properties on the ordinary copy.

* The neighbour already holds a resident unit when it could receive the extra payment, or acquires one on that ordinary incoming batch.
* At its first opportunity after $u$ pays, the neighbour makes fewer than three ordinary issues. Its next door after those issues points to $u$.

Both facts can be checked in the ordinary signed books. An earlier receipt or issue establishes residence. The first subsequent outgoing contact reveals the next door, since the hand advances only on issue. This check may use a later ordinary entry.

## The test and proof

Give $u$ two, three or four extra units at the same close on a matched copy. **Stop at the end of the first intake by which each of the original payers has sent to $u$ again.** The ordinary payer list supplies the endpoint. The test does not need to know the number of visits in advance.

**Cumulative payments cannot fall behind.** Starting at the cut, let $J$ be a station's cumulative issues and $A$ its stock at the cut including added funding plus all subsequent receipts so far. The new cumulative count at an issue opportunity is

$$
J'=\min(J+3,\max(0,A-1)).
$$

It is increasing in each argument in the weak sense. From identical initial hands, a longer prefix of the same cyclic door list contains at least as many issues on each directed contact. Induct on alternating services, holding a cleared copy idle if necessary. All cumulative directed counts on the funded copy dominate those on the ordinary copy. Individual batches need not be ordered this way. In particular each required directed ordinal has arrived by the ordinary deadline.

**One ordinary visit.** The grant gives at least three surplus units. The station issues exactly three and covers all required payers by the following intake. No second visit can enter the count.

**Two ordinary visits.** On the ordinary run there is no receipt after the first visit and before the second. A receipt in that intervening intake would create surplus and force an issue before any later receipt. That would end the specified interval early. All $q$ ordinary issues occur on the first visit. Otherwise more than three would have been required for a second payment batch without any new input. The ordinary surplus at the start was exactly $q$.

The funded copy now issues three. Only the $3-q$ extra contacts can change a payer's first response. They reach at most $3-q$ different payers and there is only one response opportunity before $u$'s second visit. Since $m>3-q$, the list cannot yet be covered. Cumulative dominance ensures coverage by the second response. The test therefore counts exactly the first two visits on the funded copy.

For a grant of size $a$, write $r$ for the number of early receipts before the second visit. The total number of issues is

$$
3+\min(3,q+a-3+r),\qquad 0\le r\le 3-q .
$$

For $q=3$ there is no early response. For $q=2$ the extra door can give zero or one. For $q=1$ the two neighbours specified above each have room to send one additional payment and the next door sends it to $u$. Thus $r=2$ on these records. Substitution gives all three columns below. The two-unit test never relies on an empty second visit becoming visible without a means of paying for it.

| Ordinary interval | With two units | With three | With four | Comparisons |
|---|---:|---:|---:|---:|
| One visit | 3 | 3 | 3 | 1,386 |
| Two visits, $q=2$ and no early payment | 4 | 5 | 6 | 429 |
| All other two-visit cases above | 5 | 6 | 6 | 870 |

The neighbour check matters. With just one ordinary issue and no early payment, two extra units would be exhausted on the first visit. A second opportunity would then leave the same count of three as a short interval. This is a limit of the argument outside the tested conditions.

## Linking the count to the ordinary history

The proof labels service opportunities to check an implication. An observer's clock here is its own receipt count. The labels do not supply elapsed time.

Recover the service labels from the ordinary contacts by the [capacity correction](../../../../chain/README.md#why-the-correction-works), allowing leading issues on either lane. The original buyer 0 receives first despite being funded above capacity. This identifies the odd lane as first on this purchase. Give a leading issue label 0 on that lane and 1 on the other. A leading issue without any earlier receipt must use the station's first opportunity. Copy the issue label plus one to the matched receipt. Immediately following a receipt, the next issues up to three use its label. Each further group of at most three consecutive issues adds two. Induction on those records reconstructs the opportunity labels. Each further group needs another visit and no gap can intervene while the station has surplus.

Separately, count the longest chain of payment handoffs, taking a maximum on receipt and making no correction for service capacity. The check compares the two **differences** at the specified closes. They agree on all 2,685 intervals at the five local credits. The label difference is two or four for one or two visits. The correspondence with the longest chain is a checked premise on this panel. Other openings require a new check.

## Test on further purchases

The [F and N experiments](TRANSFER.md) came first. After testing the visit hypotheses on the ordinary records, we predicted three issues with two units on 779 further intervals and four or five on 867. These are [S and D](../REPORTS.md#what-each-observer-has) and [P](../COUNTING.md). We also predicted five issues on all 58 further long intervals with only one ordinary issue. All predictions held. The 867 split into 287 with four issues and 580 with five. The three- and four-unit columns passed too. The ordinary and funded copies use the same prefixes at each cut. Both traversal orders give identical local responses.

The new acquisition covers 337 purchases, 1,646 available cuts and 6,584 funded branches per traversal. Counting all five menus gives 579 purchase entries and 2,685 cuts with repetitions. In the 93 two-visit cases with $q=1$, all 186 required neighbours pass the next-door test. The theorem does not require a universal fit to the numbers of visits. It gives a local outcome for every preparation satisfying the stated hypotheses. The relation of visit counts to proper time remains open.

Run `python3 -IBS visits.py` here for the ordinary premise checks and the comparison with every measured response. Run `python3 -IB follow.py` with native dependencies to reproduce the new funded branches.
