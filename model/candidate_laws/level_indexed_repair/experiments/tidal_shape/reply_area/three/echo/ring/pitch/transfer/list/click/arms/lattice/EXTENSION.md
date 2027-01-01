# Keeping the grant times in range

The [archived experiment](README.md) ends after three commands. For any prescribed finite length, keep the same words, opening choices, local readers and service order. Give both sponsors enough stock to issue three payments on every turn, for example three times the number of turns. The following change to the local thresholds prevents drift. It assumes adequate capacity for this finite apparatus.

## What the recipient counts

Number grant pairs from one. At 8 and 23 retain the threshold of $64j$ local sponsor receipts for pair $j$. At the other recipients let $g$ count the grants in **earlier pairs** in ring order 8, 21, 38, 23, 10, 3. Let $M$ be the circulant matrix with first row $(14,21,9,6,9,21)/40$. For recipient $i$ use the end of the first receipt group reaching

$$
48j+\lfloor (Mg)_i\rfloor.
$$

The laboratory can write these instruction lists in advance. They require the earlier commands and no knowledge of the initial periods. See `recentered` in [extend.py](extend.py).

## Why the same switch table holds

Count completed pairs of service lanes by $n$ for the proof. Each sponsor issues three payments per such pair and sends one to its neighbour. This correspondence is for the funded protocol only. The observers count their own turns or receipts.

First allow each of the two grants in pair $j$ to occur independently anywhere from $64j-11$ to $64j+18$, after the incoming lane for its recipient. The finite check branches over both orders, ties and all delays in this range, even allowing a grant without an incoming payment. It tracks the six next doors and unspent surpluses. Each worker issues up to three in cyclic order. Identical intermediate configurations with the same outstanding grants have the same possible continuations. The two receipt priorities cannot change these counts. Returns to 19 and 40 never limit their spending.

At turn 24 after each target, the six workers are on a four-turn cycle until the next grant. The checker starts from all four openings and closes the set of reachable configurations at the two-pair boundaries. There are 16. Every command takes every such configuration to the forecast period pair, for all allowed timings. Periods come from four return bits on the cycle. At 19 the return in the next incoming lane is grouped with the preceding triple of issues, a rotation that preserves period. The twenty-bit measurement and this extra lane lie wholly inside the repeated part.

It remains to prove the actual thresholds land inside the tested range. Let $A$ be ring adjacency, $q$ the six initial extras distributed over the workers, $C$ receipt counts, $S$ unspent surpluses, $G$ all grants so far and $b$ the indicator of 8 and 23. After $n$ pairs of lanes the issue counts are $C+q+G-S$. Each door has carried one third of its worker's issues to within $2/3$. Thus

$$
C=nb+A(C+q+G-S)/3+e,\qquad |e_i|\le 4/3.
$$

The checker verifies $M=A(3I-A)^{-1}$. Therefore

$$
C=n(I+M)b+M(q+G-S)+(I+M)e.
$$

Each row of $M$ sums to two. The last error is at most four per worker. At a relay the coefficient of $n$ is $3/4$.

* At $64j-12$, provisionally withhold the current grants. Earlier pairs are complete by induction. A relay has at most $48j+(Mg)_i-9+6(21/40)+4$ receipts, strictly below its threshold. By monotonicity no first grant can trigger early.
* At $64j+18$, allow outstanding grants to remain withheld. Every branch in the check has each surplus at most four at this cut, including incomplete pairs. Since $G\ge g$, a relay has at least $48j+(Mg)_i+13.5-8-4$ receipts. It has reached the threshold. The sponsor-counted recipients reach theirs exactly on the target.

The bands are disjoint. This proves the induction and extends the measured pair process to arbitrary finite lengths with the stated recentering. The archived three-command runs use the original thresholds. The full replay checks their grants fall inside these same bands directly.
