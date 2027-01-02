# Three payments reverse an interval comparison

**2a and 2b · Level-indexed repair v0.1 · bounded Level 202, seed 1486.**
Observer 23 receives payments from 38 and 40. Three comparisons reverse
when the preparation changes. If each link has constant delivery within
each trial, **38 and 40 cannot both keep the same interval ratios**.
Each may choose its own origin and unit in each trial.

[Records and preparation](../../../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/PHASE_CLOCK.md)
· [Earlier two-link test](../TURN_LIMITS.md) · [Exact replay](read.py)

## What 23 records

Register 21 with 38. Use the active trials, with the initial unit routed
via 3, the hold command and wait 68 for this example. Match payments by
direction and ordinal. For each issue at 38, count how many payments
from 40 reached 23 **before** the matching receipt there.

| Receipt priority and purchase shift | Entry 2 at 38 | Entry 140 | Entry 152 |
|---|---:|---:|---:|
| Reversed, 0 | 2 | 92 | 100 |
| Ordinary, 2 | 1 | 93 | 99 |

Compare each triple's middle date as a fraction of its full span.
For 38 use the three issue entries above. For 40 use its working issues
**2, 93 and 100** to 23. On the first row 38's payments arrive later,
earlier and later respectively than 40's three payments. Starting later,
ending later and moving the middle earlier makes 38's fraction strictly
smaller. On the second row it is strictly larger. A constant delay per
directed link cancels within each fraction. This proof only uses
38 → 23 and 40 → 23. It permits arbitrary turn lengths at both readers.

The full journal at 38 agrees across the active trials. At 40 the signed
payment words in the example agree only through entry 140. Yet at its
three working issues, entries 7, 326 and 351, the two prefixes have
identical counts of each word through length four, including shorter
initial words. If 38's fraction transfers, 40 cannot use one fixed
additive price per symbol with up to three predecessors followed by
one fixed increasing conversion. Such a prescription gives the same
three readings on both copies. More history or a changed conversion
could matter.

Across 34 distinct priority and shift combinations, 120 pairs give
two reversals among the issues from 38. All cross priorities. None
finish before entry 152. In every such pair on either route, 40's
signed prefixes have already diverged before the last comparison.
Whether physical intervals transfer at either observer is a premise.

## Allow independent turn lengths at 40

Keep interval ratios at 38 fixed. Add the 41 issues from 38 to the 80
receipts in the [two-link test](../TURN_LIMITS.md). The cap $R$ on
longest over shortest turn at 40 within each trial now **fails at
1.123021 and works at 1.123022**. The earlier cap of 1.121534 sufficed
for the receipt windows alone. The three links here are 40 → 23,
23 → 38 and 38 → 23, each with its own constant positive delay in each
trial. A turn is the interval between successive issues from 40 to 23.

Choose common comparison dates $T_j$ for 38 by matching its units
and origins across trials. Translate 23's dates by adding the delay
23 → 38. Then the date there corresponding to entry $j$ at 38 is
$V_j=T_j+b_jD$, where $b_j$ is one for an issue, zero for a receipt,
and $D$ is the sum of the two delays between 23 and 38. The matched
entries have the same order at both ends. Let $k_j$ count prior receipts
from 40 at 23. For $i<j$ set $d=k_j-k_i$. If turns at 40 lie between
$l$ and $Rl$ then

$$
\max(0,d-1)l < V_j-V_i < (d+1)Rl.
$$

The lower bound uses strict local order even when counts tie. The
upper bound requires $k_j<160$ because the next payment must exist.

* At 1.123021 the [34 terms](lower.json) give priority, shift, lower
  or upper inequality, entries $i,j$ and a positive integer multiplier.
  Adding them cancels every $l,D$ and all dates except a positive
  multiple of $T_{233}-T_{129}$ which would have to be negative.
* At 1.123022 the [assignment](caps.json) gives 38's dates and
  a row of priority, shift, $D,l$ for each pattern. In units scaled
  by a million, set $g(z)=lz$ for $z\ge0$ and $g(z)=Rlz$ otherwise.
  For the translated arrival of 40's ticket $k$ use the maximum of
  $V_j+1+g(k-k_j-1)$ over $k_j<160$. The reader checks every turn
  length and each strict placement relative to these arrivals, including
  the final tickets. Any positive split of $D$ and any positive delivery
  from 40 recover issue dates for those three links.

Run `python3 -IBS read.py`. The 272 active settings repeat each of
34 patterns eight times. All 4,114 placements are checked on the
distinct patterns. These are retrospective checks on selected contacts.
Extension to all eight books, a physical duration and the separation of
travel from handling remain open. No OpenWave row closes here.
