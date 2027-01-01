# Three internal contacts and one area calibration

**2a and 2b · OPH-15 and OW-26.** On the two outlet clocks of 33, ask which of the latest payments stayed inside each pair. For this record a two-budget area calibration balances the entropy slope on all three pairs, with the same gain. A new order change at the same work volumes makes it fail on two pairs.

[Signed controls](controls.json.gz) · [Funding plans](controls.py) · [Replay](inside.py) · [Earlier circuits and survey copies](BUDGETS.md)

## What counts as an inside record?

Use the same four homes at Level 2, seed 2026 with reversed priority. At each terminal issue by 33 compare the latest numbered payments. Test each pair $\{0,j\}$, with $j=7,65,33$. For the last pair the clock is inside. Keep the last issue of each member only if it went to the other member. Identify each issue and receipt as one contact. The joint reading $Y_j$ is $+$ if 0 last paid $j$, $-$ if $j$ last paid 0 and empty otherwise. No two neighbours last paid each other here.

This is a choice of regional information. Both internal directions are retained, and no outside payee is named. It asks a different question from the [full pair of last doors](MIXTURE.md), whose entropy slopes conflict across cuts. An empty reading describes these two last issues only. Neither home can in general determine the joint reading on its own.

Supply a single bit $C$ from the following comparison at the mark. Set it to one when **both** tests pass.

1. Observer 33's first signed entry in this purchase was an issue. The local entry and the registered start of the purchase identify a grant starting at 33.
2. Every leaf's last issue went to collection. Observer 33 already knows this for itself. Ask 7 and 65 whether either last paid 0.

At each outlet use $S_j=H(Y_j\mid C)$ in nats on the pooled records. The laboratory supplies the cleared purchase boundaries, and marks from different homes are compared on those boundaries. No elapsed time conversion is required.

## Why each additional internal payment has the same price

The [balanced circuit](BUDGETS.md#what-changes-at-a-mark) has 108 marks per outlet. Among the 63 starting at 33, each of the 21 closing records for that outlet occurs three times. If every leaf paid a collector, 7 and 65 each have two collector doors and 0 can point to any of the three leaves. Those twelve records each occur three times. Thus on the 36 marks with $C=1$ every pair has **12 positive, zero negative and 24 empty** readings. An extra positive reading in place of an empty one contributes $\ln(24/12)=\ln 2$ to the entropy differential before division by 108.

Both tests matter. For the comparisons that move mass only within $C=1$, suppressing one or both tests in the conditioning changes the price. These are positive and empty counts on the stratum containing the changed marks. Negative counts do not move.

| Information used | 7 or 65 inside with 0 | 33 inside with 0 |
|---|---:|---:|
| Both tests | 12, 24 | 12, 24 |
| Only the first | 18, 30 | 27, 36 |
| Only the second | 12, 36 | 24, 24 |
| Neither | 18, 54 | 72, 36 |

The price is the log of the second count divided by the first. Only the first row gives all three the same price.

## Two budgets and the third cut

Use the three settings $L,M,H$ on each outlet in the [rotation test](MIXTURE.md#what-the-observers-change). All leaves paid collectors. Observer 0 last paid 65, 7 and 33 respectively. Read the midpoint section for each pair on the same survey copies. Write $B_n=(24n A_n)^2$ at purchase budget $n$. The table gives $B_n$ when 0 last paid elsewhere and when it last paid the inside leaf, in that order. It holds for all three cuts.

| Budget | Outlet 0 | Outlet 1 |
|---|---:|---:|
| 6 | 527, 480 | 431, 384 |
| 15 | 2879, 2760 | 3119, 3000 |

Let $p,q$ be the two area drops on the first row, and $r,s$ on the second. For example $p=(\sqrt{527}-\sqrt{480})/144$. Then $p<q$ and $r>s$ by rationalizing the differences. Requiring the same drop at the two clocks fixes a unique average for these budgets, using the areas alone.
$$
 f=\frac{r-s}{r-s+q-p},\qquad
 A=fA_6+(1-f)A_{15},\qquad
 g=fp+(1-f)r=fq+(1-f)s.
$$
Here $f\simeq0.1329292$. Calibrate the gain once as $\eta=\ln 2/g\simeq189.0711$ nats per unit of work area. The information choice and the two budgets were selected on the earlier records.

**One positive integer budget cannot suffice** for a common gain. At 0/7 it would require $B_L=B_H>B_M$ at each outlet with the same area drop at both. Write the budget as $n+18k$, $1\le n\le18$. By [restoration](BUDGETS.md#why-varying-the-budget-cannot-give-stationarity) all differences of the squared-area numerators are affine in $k$. Except for residues 6 and 15, at one outlet either $B_L-B_H$ has a strict sign that persists or $B_L-B_M$ starts nonpositive and cannot increase. The replay checks intercepts and slopes. At 6 and 15 the drops in $B$ are respectively $47+144k$ and $119+144k$ at both outlets. But $B_L$ at outlet 0 minus its value at outlet 1 is respectively $96+288k$ and $-240-288k$. The drops in area therefore differ. The minimum of two concerns positive sums of ordinary midpoint areas with one gain.

## Which variations does this cover?

Keep unchanged all marks starting elsewhere than 33, in distribution. Within the 33 starts keep the distribution of the bit **did 7 last use the same numbered collector door as 33?** Hold the mean work volumes separately for each value of that bit on each outlet, at all budgets. This extra comparison restricts the admitted changes. It is distinct from $C$.

By the [volume rank check](MIXTURE.md#all-changes-preserving-mean-volumes) these constraints fix the mass in each volume class within each bit value. Across both outlets the classes consist of sixteen singletons, ten pairs and two triples. In every pair the bit distinguishes the two settings. On each triple it is one throughout. The triples are exactly $L,M,H$ on the respective outlets. Thus **arbitrary redistributions within the two triples** exhaust the possible changes of closing frequencies under these controls. This statement concerns ensembles. A prescribed funding circuit can have fewer degrees of freedom.

At either clock let $d_j$ denote the change in the number of $+$ readings per 108 marks. The $C=0$ records stay fixed, the $C=1$ probability of $+$ becomes $1/3+d_j/36$, and the mean area changes by $-g d_j/108$. For every allowed redistribution, including endpoint mixtures,
$$
 \Delta S_j+\eta\Delta\langle A\rangle_j
 =-\frac13 D_{\rm Bern}\left(\frac13+\frac{d_j}{36}\,\middle\Vert\,\frac13\right).
$$
This follows by expanding the binary relative entropy. The right side has zero first derivative at balance. The two original exchanges per outlet vary two independent directions. In the notation of [the original circuit](BUDGETS.md), changes $u$ from $L$ to $M$ and $v$ from $M$ to $H$, measured per 108 marks, give $(d_7,d_{65},d_{33})=(u-v,-u,v)$.

## New orders, including one failure

The [new funding programs](controls.py) give another balanced circuit and eight changes, all 648 purchases after the same six warm-up grants. Each row below exchanges the two orders starting from the same next doors, once in each direction. Starts are numbered after warm-up. The four digits give the next doors in order 0, 7, 33, 65. The predictions for 33 starts with all leaves paying collectors and for the 6 and 15 area comparison preceded the new native replay. The compact conditioning bit and the separate volume controls above are retrospective. The short tests were chosen using the transition census and earlier surveys.

| Starts | Opening | First order | Replacement | Middle closing records | Outlet | Calibration |
|---|---|---|---|---|---:|---|
| 5, 11 | 1220 | 0,0,33,7,65 | 7,65,33,0,0 | 0112 → 1112 | 0 | Holds |
| 20, 26 | 1112 | 0,0,33,7,65 | 7,65,33,0,0 | 0220 → 1220 | 1 | Holds |
| 35, 41 | 2102 | 0,33,7 | 7,33,0 | 0110 → 2212 | 0 | Fails at 0/7 and 0/65 |
| 48, 54 | 1112 | 65,33,0 | 0,33,65 | 1120 → 2222 | 1 | Holds |

Funding totals, total issues at each home, the final doors, both clocks' mark positions and the full distributions of work volumes agree. Only the middle mark changes among the 33 reports. The two five-purchase exchanges preserve every numbered terminal payment in order and make the direct $L$ to $H$ comparison. The short exchanges reverse the two surrounding terminal payments. Both change the additional bit at 7.

On the third row 0 changes from paying 65 to paying 7. Both settings have $C=1$. The entropy prices still apply. The drop at budget 6 is $p$, while at 15 it is $s$ in place of $r$. Per unit fraction transferred from the balanced circuit to its alteration, the residual slope for 0/7 is **positive**, $\eta(1-f)(r-s)/108\simeq0.00018915$ nats. At 0/65 the error is its negative and at 0/33 it is zero. On the last row the original outlet-1 area drops apply even though the additional bit changes.

This leaves two separate open premises. Which comparisons select a physical fixed-volume variation? Does the entropy of these internal contacts account for the physical bulk term? The tests use work lengths on matched copies. They do not identify proper area or gravitational strength.

Run `python3 -IBS inside.py` here. In the reference environment `python3 -IB inside.py --acquire` repeats the nine new circuits and checks their digest.
