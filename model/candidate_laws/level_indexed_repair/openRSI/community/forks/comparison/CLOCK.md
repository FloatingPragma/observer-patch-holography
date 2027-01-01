# The clock of 129 predicts a change in work area

**2a and 2b · [PRICE surveys I and II](../PRICE.md#equal-volume-with-a-live-feeder).** Start a counter on a receipt from the neighbour on the funded side. Stop 322 receipts **from that neighbour** later. Observer 129 reads **420–422** total receipt gaps on I and **423–425** on II, at every recurring phase tested. The neighbour can independently tell the surveys apart. No one has to announce a cut.

Longer local intervals along the route to 129 predict the full work response of 129 and its three neighbours. They give equal volume, and a smaller area by $0.0002041111$ on II. Moving the inlet within each survey changes neither prediction. On II, two funding directions even allow 129 to recover the response from its own clock alone, given the leaf at 134.

[Replay](clock.py) · [Original books](../price.gz) · New entrances at [96](root_96.gz), [56](root_56.gz) and [37](root_37.gz) · [Acquisition](acquire.py)

## A clock along the route

Use the cleared single trips and three cyclic doors of PRICE. Count every inbound payment at the core boundary as an input. Take the route from this boundary to 129. At each worker $v$ on it, $H_v(j)$ is its own receipt credit on receiving payment number $j$ from the preceding worker. For the root use the feeder as that worker. Measure
$$
 \rho_v=\frac{H_v(j+n)-H_v(j)}{3n}
$$
across a repeating cycle of $n$ calls. Only the recipient and the identity of the incoming contact are needed. The endpoints are real events in one book. Separate workers may start at different phases.

Each receipt finances one issue. A complete cycle closes all hands in the branch. Thus $\rho_v$ is the number of turns per incoming call. Each turn answers the parent exactly once. This is also the return coefficient of that branch in a complete turn purchase by the [branch balance](../PRICE.md#from-closed-purchases-to-the-reading).

The reader drops 100 gaps, finds the shortest repeating prefix in the next 95% and checks the rest. A match in a finite word alone need not imply recurrence. The [tree calculation](../THEOREM.md#counting-on-two-clocks) checks the period and number of returns separately. The reported span uses the **last** full local period of each stream. For verification the replay checks these spans all start after a legal cut with actual issues at every home, using 16,384 entrances at 56 and 4,096 elsewhere. The short timing tests below check every available interval directly, including earlier ones. Here are the measured pairs $(n,H_v(j+n)-H_v(j))$.

| Survey | Route within the core | Local count and credit span in route order |
|---|---|---|
| I | 38 → 33 → 96 → 129 | (16784, 22689) · (2521, 3384) · (141, 165) · (55, 72) |
| I | 37 → 38 → 33 → 96 → 129 | (16784, 19305) · (6435, 7563) · (2521, 3384) · (141, 165) · (55, 72) |
| II | 64 → 129 | (772064, 1066383) · (2521, 3312) |
| II | 96 → 129 | (772064, 1066383) · (2521, 3312) |
| II | 56 → 35 → 38 → 33 → 96 → 129 | (772064, 887535) · (295845, 346413) · (115471, 151704) · (16856, 19377) · (6459, 7563) · (2521, 3312) |

## Recovering the shape

Start with $u=0$ just outside the core. At each successive worker replace
$$
 \boxed{u\gets\rho_v+\rho_v^2u.}
$$
This returns $J_{vv}$, the number of turns there per unit bought there in the response $J=(3I-\mathrm{Adj})^{-1}$. Indeed a grant at the parent $p$ gives $J_{vp}=\rho_v J_{pp}$. A grant at $v$ gives $J_{vv}=\rho_v(1+J_{pv})$. The two off-diagonal entries agree by symmetry. This proof requires the tree, closure and the stated boundary convention. No purchases enter the clock calculation.

Equivalently, set $t=1$ outside, multiplying by each $\rho$ down the tree. A worker $v$ gets a vector with entry $t_v/\sqrt{t_p t_w}$ on each edge $p\to w$ of its route and zero elsewhere. Include the first edge from outside. The squared norm is the recurrence above. Inner products give $J_{vw}$, since beyond the common route each continuation multiplies the response by its successive $\rho$ values. This gives the work embedding from clock intervals up to an orthogonal change of frame.

Write $u$ for the result at 129 and $L=1/\rho_{129}$. Of its three branches, one points towards the inlet, one towards leaf 134 and one away. Their **return coefficients for a grant at 129** are respectively
$$
 r_{\rm in}=L-1/u,\quad r_{134}=1/3,\quad r_{\rm out}=8/3-L.
$$
The leaf receives only from 129. The outward formula is the balance of the passive branch rooted at 129. The inward formula follows by adding the third branch to that balance. On II, alternate the incoming side between 64 and 96. Then each is outward once, so the two measurements $L_{64},L_{96}$ at 129 alone give $u=1/(L_{64}+L_{96}-8/3)$. This argument assumes the core and the cut convention are unchanged. A single direction alone hides the upstream response. For example, admitting through the parent with its other core branch removed can leave the whole recurring downstream word per call unchanged, while setting $r_{\rm in}=1/3$.

The [work Gram matrix](../PRICE.md#from-closed-purchases-to-the-reading) is $G_{ij}=r_i\delta_{ij}+u(1-r_i)(1-r_j)$. With the leaf, the determinant is $V=(8u-3)/9$. Write $L_*=4/3+1/(2u)$. The area argument $Q=\operatorname{tr}G-1+V$ is
$$
 \boxed{Q=4/3-1/(2u)+V+2u/3+2u(L-L_*)^2.}
$$
This follows by substitution. Thus at fixed volume the work area is smallest where the two nonleaf responses match, since [area increases with $Q$](../../../../experiments/tidal_shape/reply_area/three/SURFACE.md).

All five routes give $u=552/1049$ and $V=141/1049$. The clock gives $L=55/24$ on I and $2521/1104=L_*$ on II. Their difference $3/368$ predicts $Q_{\rm I}-Q_{\rm II}=27/386032$. The predicted diagonal difference $G_{96,96}-G_{64,64}$ is $6/1049$ on I and zero on II. The reader holds out all purchased turns until these predictions have been made. Then the four-by-four response and all entries of $G$ agree in every case, including the purchases with the feeder attached and its inbound payments counted.

## Short timing tests and transfer

Let $p$ be the neighbour paying into the branch at 129. Compare only successive identified receipts. Each table entry is a duration on the receiving worker's credit clock. The numbers in parentheses count starting phases per local period.

| Receiver | Sender | Ordinal difference | I | II |
|---|---|---:|---|---|
| 129 | $p$ | 322 | 420 (5), 421 (16), 422 (34) | 423 (2449), 424 (63), 425 (9) |
| $p$ | 129 | 141 | 969 (21), 972 (3) | 963 (27), 966 (1077) |

In 141 turns at 129 the leaf answers 47 times. The other child answers 52 or 53 times on I and 54 or 55 on II. Indeed these are the counts in 141 consecutive child calls, from the [turn words](../PULSES.md#forecast-before-the-first-call). Changing the order of children permutes the starting phases here. The nonleaf arms on II have the same rooted shape. Thus the corresponding 141 gaps between payments back to $p$ use 323 or 324 calls on I, and 321 or 322 on II. The parent calls once per three receipts. This gives the second row. In any 423 consecutive receipts at 129 the same child counts apply, since each three consecutive issues include one call to each. The block contains at least 323 payments from $p$ on I and at most 322 on II. Begin that block on such a payment to get the first separation.

The replay tries every starting phase. For **one elapsed interval** every smaller positive ordinal difference overlaps in the two surveys. Keeping an ordered sequence of consecutive gaps instead separates them at 64 gaps for 129 and 28 for its parent. These tests discard the sender's name after selecting the stream. They compare durations across all five placements.

The timing test was designed using the original PRICE books. Before inspecting the two new II books we predicted the 322-ordinal range, 3,312 receipts per 2,521 ordinals at 129, and 7,563 per 1,104 in the other direction. At inlet 96 all 403,734 and 176,804 long intervals passed. At inlet 56 all 5,825 and 2,551 passed. Before inspecting the new I books we predicted both short ranges and the analogous 72 per 55 and 165 per 24. At inlet 37 all 504 and 220 long intervals passed. Overlapping windows are dependent.

## A bound without a delivery model

Compare the same two workers, 129 and 96, on I and on II entered via 96 or 56. At 96 write $C_j$ for receipt of the $j$th payment back from 129 and $C_j^-$ for the previous local receipt. At 129 let $U_j$ be the credit funding that payment. The call funded by $C_j^-$ leads to $U_j$, possibly via child replies. The replay matches both directions. Any common dating strictly respecting local and payment order has $C_j^-<U_j<C_j$.

From $U_j$ to $U_{j+141}$ there are 423 gaps at 129. On I this interval strictly contains the one from $C_j$ to $C^-_{j+141}$ at 96, with at least 968 gaps. On II it lies strictly inside the interval from $C_j^-$ to $C_{j+141}$, with at most 967 gaps. Thus mean durations per receipt gap on these intervals obey
$$
 \frac{t_{129}^{\rm I}}{t_{129}^{\rm II}}
 \frac{t_{96}^{\rm II}}{t_{96}^{\rm I}}>\frac{968}{967}.
$$
Origins and separate fixed clock gains cancel. Variable handling and changing propagation both remain possible.

These are observer clocks and a reconstruction of work distances. The measured inputs include the route, the leaf condition, the boundary and recurrence. Converting the resulting ellipsoid to a physical surface still requires an independent range calibration. No propagation speed, gravitational lapse or stationarity law follows from the differing clock readings alone.

Run `python3 -IBS clock.py` alongside the clearance and purchase checks.
