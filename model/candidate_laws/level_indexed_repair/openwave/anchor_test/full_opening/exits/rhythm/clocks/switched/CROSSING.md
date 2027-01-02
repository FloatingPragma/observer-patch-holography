# A comparison at 111 issues

**2a and 2b · Level 0, seed 1744.** At observer 18 two preparations give the same 111 issues between different numbers of messages from 11. Would an independent timer at 18 assign them the same duration? Together with a corresponding comparison at 11 and equal durations for repetitions at one placement, a positive answer would force a clock ratio of 39/37. These are tests of the level-indexed repair reference law. Its books establish the counts. The timer remains an open part of the search for a final law.

[Four original placements](README.md) · [Original books](books.json.gz) · [Lower grants and fifth placement](crossings.json.gz) · [Offline replay](crossing.py) · [Native acquisition](crossing_acquire.py) · [A competing clock](ONE_BIT.md)

## What repeats

Use the settled opening with placement 1 and stock four. Give 2,199 units in one admission to each of 0, 10, 12, 14, 16, 17, 22, 24 and a ninth worker x. No further grants enter. Keep the registered alternating service. Work separately within each intake priority.

Number the original 11 → 18 payments from one at release. Observer 11 cuts its book just before issue and counts credits. Observer 18 cuts just before receipt and counts issues. Each word includes the first marker and excludes the last. Keep the order of all signed contacts, including payer or door. The projection omits embedded clock reports and absolute origins.

For each candidate length, starting at one payment, try every starting marker that leaves room for two copies. Require consecutive identical words at **both** stations and unequal positive local counts per copy. These are the shortest such copies on the first three archived placements. At 31 all individual intervals give the same pair of words with equal counts.

| Ninth donor | Payments per copy | Cuts | Credits at 11 | Issues at 18 |
|---:|---:|---|---:|---:|
| 15 | 116 | 2, 118, 234 | 348 | 324 |
| 35 | 39 | 2, 41, 80 | 117 | 111 |
| 28 | 47 | 2, 49, 96 | 141 | 135 |
| 31 | 1 | 2, 3, 4 | 3 | 3 |

Each list repeats from marker 2 through the last complete copy on file. Starting at the original marker 25 works as well. The minimum refers to this marker, this signed alphabet and these four archives.

At x = 35 one copy from marker 2 to 41 gives 117 credits at 11 and 111 issues at 18. At x = 31 the **same** markers give 117 credits at 11. To get 111 issues at 18 there, stop two payments earlier at 39. Marker 39 serves only to compare the two preparations locally at 18. The comparison between stations still uses the same pair of original payments at both ends.

## What an independent timer could settle

Let $D_u(x,k)$ be the positive elapsed reading at observer $u$ from marker 2 to marker $2+k$ in fixed local units. Two conditions suffice.

1. At x = 31, consecutive copies of the one-payment exposure add equal durations. It suffices that $D_{18}(31,39)/D_{18}(31,37)=39/37$. A test of doubling alone leaves this ratio open.
2. Equal counts transfer to equal durations on the two local comparisons. Thus $D_{11}(35,39)=D_{11}(31,39)$ and $D_{18}(35,39)=D_{18}(31,37)$.

Substitution gives

$$
\frac{D_{11}(35,39)/D_{18}(35,39)}
     {D_{11}(31,39)/D_{18}(31,39)}
 = \frac{D_{18}(31,39)}{D_{18}(31,37)} = \frac{39}{37}.
$$

The gains of the two instruments cancel. Even a common unknown multiplier on both equal-count transfers would cancel. Interpreting the result as a relative rate over matched exposures also requires control of the changes in propagation delay between the endpoint payments.

This inference assumes nothing about uniform spacing inside a copy at 35. It does require that the shorter 31 blocks and their concatenations qualify as exposures. If only the original 240-marker spans at 11 and 18 and their first three repeats qualify, none of the unequal placements reaches an equal count with 31 on either book. For example 702 and 720 first agree at 40 and 39 copies respectively. Those original markers count payments from 0 at 11 and from 17 at 18.

**Why repetition leaves a choice.** With $k$ matched payments and $N$ own counts, $D_u=g_u\sqrt{kN}$ with fixed positive gains is additive on repetitions of identical blocks. Repeating the block multiplies both $k$ and $N$ by the repeat count. This clock predicts the square root of 39/37 for the double ratio. At 18 it assigns the two 111-issue blocks durations in the ratio $\sqrt{39/37}$, where count alone gives one. An independent timer could resolve this difference. Defining elapsed time by the count would assume the proposed answer. The books alone establish neither duration condition.

## A lower grant and its control

On fresh copies reduce the grant at each donor from 2,199 to **89**. At 35 and 31 the two signed words between payments 2, 41 and 80 at each observer reproduce those in the original archive. At 88, the 18 word at 35 from marker 79 to 80 differs from its counterpart from 40 to 41. At 31 the two reference words still agree. The native acquisition tests both priorities and both traversal orders. Every positive dose below 89 at 35 fails to give the specified two 39-payment copies at the specified cuts with counts 117 and 111. This minimum makes no claim of a repeated exterior or a sustained supply after the cuts.

The additional archive holds the full signed pages through clearance for doses 1 through 89 at 35 and 88 and 89 at 31. It also contains the early pages of the [fifth placement](ONE_BIT.md#a-fifth-switch-separates-the-predictions). The independent reader reconstructs each posting from the initial hand, intake priority and admission, with no model dependencies.

* Run `python3 -IBS crossing.py` for the archive checks and shortest copies.
* Run `python3 -IB crossing_acquire.py` with the model dependencies to reacquire the additional records and compare every page.
