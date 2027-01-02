# Can observer 16 use paid work as a range?

**2a and 2b · bounded Level 202, seed 1477, q97.** On the [closed balance](../../README.md), observer 12 prices the unit arriving at 25. Retain it, park it or replace it. After clearance observer 16 buys one unit at entry 172 and receives three consecutive replies on credits 87, 88 and 89. They arrive from 33, 7 and 29 on every branch. The price assigned to the middle trip by separate one-unit purchases changes **outside the entire recorded past of these three returns**.

## Which records agree?

Follow the [buyer census](../census.json.gz) by matching each pair's numbered payments. The first six transfers are
$$
16\to33\to16\to7\to16\to29\to16 .
$$
Work back from the four [earlier books](../past.json.gz) along their local orders and incoming tickets. Exactly 124 contributing prefixes, 7,528 entries in all before this purchase, agree byte for byte. The prefix at 25 ends at entry 220, before the withdrawal at 221. At 12 it ends at 328, before the first meter purchase at 330. All meter purchases and withdrawals lie outside the matched prefixes. The six subsequent tickets agree including their carried labels. This argument uses only the recorded order. An experimenter who chose the withdrawal has additional information.

## Which work changes?

Use separate copies for each buyer. Let $p_{ij}$ count issues at $j$ from a single purchase at $i$, through clearance. Test the proposed squared range $N_{ij}/3$ where $N_{ij}=p_{ii}+p_{jj}-p_{ij}-p_{ji}$. These are **open single purchases**. A closed cycle of the balance is a different operation.

| Pair | Retained or replaced, $N$ | Parked, $N$ |
|---|---:|---:|
| 16 and 33 | 1 | 1 |
| 16 and 7 | 3 | 4 |
| 16 and 29 | 1 | 1 |
| 33 and 29 | 1 | 1 |
| 33 and 7 | 3 | 3 |
| 29 and 7 | 4 | 4 |
| 5 and 12 | 3 | 2 |

For the middle pair, $(p_{77},p_{7,16},p_{16,7},p_{16,16})$ changes from $(7,7,4,7)$ to $(6,5,4,7)$. Follow each single purchase from 16, 33, 7 and 29 on the retained and parked copies. The first different destination is transfer 103, 102, 100 and 98 respectively. In each case 38 sends to 21 or 61. Replacement restores the full routes. Thus the census measures a real difference in the **later work**.

## Two calibration tests

* **Timing.** Suppose stationary distances are proportional to $\sqrt N$ on each branch, with arbitrary units per branch. Model the round trips by two direct light flights after removing delays. The predicted middle to first ratio of net flight times is $\sqrt3$ on retention and $2$ on withdrawal. Both cannot be fixed by the same deterministic function of the matched early histories. This permits any earlier clock readings and any delays consistently determined from those records. If each ideal flight duration may be multiplied by a factor in $[1-e,1+e]$ to fit a common pair, the two ratio intervals intersect only for $e\ge ((4/3)^{1/4}-1)/((4/3)^{1/4}+1)$, about 3.59%. This is sharp for that comparison. Use opposite extreme factors for the first and middle flights on the two branches and adjust each branch's unit.
* **Bearing.** Fit only the four homes 16, 33, 29 and 7 as a Euclidean tetrahedron. Twice the Gram matrix in squared units $N$, based at 16, has leading minors $2,3,16$ on retention and $2,3,18$ on withdrawal. Both tetrahedra exist. The angle at 16 between 33 and 29 stays at 60 degrees. The angle between 29 and 7 goes from 90 degrees to $\arccos(1/4)$, about 75.52 degrees. A change of frame orientation or scale cannot remove this difference. These angles come from the later work. The three early returns have no independent angular measurement establishing a bend.

## Would motion suffice?

Consider one branch at a time. Interpret the initial ranges in 16's inertial frame as $s,rs,s$, where $r=\sqrt3$ or $2$. Assume the purchase starts the first round, all three rounds have the same elapsed duration $2R/c$ and relays respond immediately. Then each turnaround is at range $R$ at time $aR/c$, with $a=1,3,5$ in order. If all three targets move no faster than $\beta c$ relative to 16, each initial distance $d$ obeys $|d-R|\le a\beta R$. For the long arm and the earliest short arm this gives

$$
 \beta\ge\frac{r-1}{a_{\rm long}+r a_{\rm short}} .
$$

Choose $R=s/(1-a_{\rm short}\beta)$ and constant radial velocities $(R-d)c/(aR)$ to attain the bound on these three rounds. The recorded order requires at least 15.47% of light speed on retention and 20% on withdrawal, to the displayed precision. Even permitting arbitrary permutations gives $(r-1)/(r+5)$, at least 10.87% and $1/7$ respectively. Only the displayed order occurs among all 504 releases with three successive direct returns at 16.

This is a test of a proposed clock and ruler. On either branch alone, stationary reflectors can also give equal rounds by waiting $2(rs-d)/c$ at each target. The tickets do not establish instantaneous relays, equal proper durations or actual motion. An independent comparison inside one response is needed before inferring a speed or using these prices to measure inertial mass.

## A bound without equal clock intervals

Use direct light and immediate relays again. Allow each of the three round durations to differ, requiring only that each match between retention and withdrawal, as for a fixed clock on the recorded past. Denote their half durations times $c$ by $R_1,R_2,R_3$. Put $y=R_2/R_1$ and let $x$ be the initial short distance divided by $R_1$, independently on each preparation. The first two turnarounds give
$$
 |x-1|\le\beta,\qquad |rx-y|\le\beta(2+y).
$$
The parked lower bound and the retained upper bound must overlap,
$$
 \frac{2-4\beta}{1+\beta}\le y\le
 \frac{\sqrt3+(\sqrt3+2)\beta}{1-\beta}.
$$
Thus $(2-\sqrt3)(1+\beta^2)\le(8+2\sqrt3)\beta$. At least one target must move at least **2.3385%** of light speed in this account. The sharp lower bound is about 0.02338567. Take $x=1+\beta$ on retention, $1-\beta$ on withdrawal, $y$ at equality and $R_3=R_1$. A constant radial speed to each turnaround suffices.

**If the targets start by approaching 16.** Suppose their initial radial velocities are negative and each coasts until reflection in 16's inertial frame. Allow a closest approach before reflection. The initial displacement has negative scalar product with velocity, so the first parked range requires $x>\sqrt{1-\beta^2}$. At the second retained reflection apply the same inequality on squared lengths. Consequently
$$
 y>z=\frac{2\sqrt{1-\beta^2}-2\beta}{1+\beta},\qquad
 y^2<3(1+\beta)^2+\beta^2(2+y)^2 .
$$
For $0\le\beta\le0.05$ the difference $y^2-\beta^2(2+y)^2$ increases for $y\ge z$. Substituting $z$ yields a necessary inequality whose left side decreases relative to the right as $\beta$ increases. Its threshold is between 0.04631481 and 0.04631482. Requiring ranges to be nonincreasing right up to reflection instead gives $x\ge1$ and $y\le\sqrt3(1+\beta)$ on the respective branches, hence $2-2\beta\le\sqrt3(1+\beta)^2$ and $\beta\ge0.04829865$.

These are conditional speed requirements. Initially inward motion with unrestricted later acceleration need not maintain either improvement. The [recoil test](../../recoil/README.md) concerns an incoming massive transfer and a coasting launcher. Here a grant at 16 starts the experiment. Inferring approach in 16's frame for this and all three targets from the other trial would require separate evidence.

**Timing uncertainty.** Allow matched waiting times on both preparations, including storage at a target. Define $2R_j/c$ as the net time in flight in round $j$ and $t_j^*=(2\sum_{i<j}R_i+R_j)/c$. Suppose the total waiting through round $j$ is bounded by $(1/\lambda-1)t_j^*$ for $j=1,2$, with $0<\lambda\le1$. Then the same joint argument gives $\beta\ge0.02338567\lambda$. Indeed $R_j$ is the mean of the target's distances at receipt and dispatch. During a hold of duration $h$, the two leg lengths can differ by at most $ch$. Thus the mean date of receipt and dispatch is at most $t_j^*$ plus all waiting through that round. Replace $\beta$ by $\beta/\lambda$ in the two absolute-value inequalities. No bound on total waiting has been identified on these records.

Run `python3 -IBS read.py` here for the [retrospective comparison](read.py).
