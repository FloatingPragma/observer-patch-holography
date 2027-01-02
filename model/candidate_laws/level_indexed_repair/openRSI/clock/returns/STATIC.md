# Can fixed delivery delays hide the pulse?

**2a and 2b · Level-indexed repair, bounded Level 202, seed 1486.** A detector can register a payment after first light. The [variable-delay construction](ECHO.md) preserves every signed book and every proper interval. Here the recorded orders rule out **any constant proper delay per directed link** transferred from a flat calibration, under the clock and pulse assumptions below. Two late returns to 8 test the variation of a travel time without a first-light stamp. A comparison at 23 covers the remaining direction.

This is a conditional exclusion. Neither a proper oscillator nor the transfer of a detector calibration is established by these records.

## The two late returns

Use the [signed orders and funding](README.md#paid-comparisons) and [the threshold menu](MENU.md). Each intake at 8 includes one payment from 19 and is indexed by the number of that sponsor's triple. Two priority orders identify simultaneous arrivals, assuming priority changes only their order. The [reader](static.py) selects the following indices.

| Panel | Priority pairs | $j$ | $J=j+4$ |
|---|---:|---:|---:|
| Three pulse panels | 352 | 194 | 198 |
| Separate purchase thresholds | 144 | 196 | 200 |

For each $i=j,J$, payments from 21 reach 8 alongside triples $i-4$ and $i$. Between those two payments, including the second response, 21 responds twice. Its two intakes include payments from 8 sent in response to triples $i-3$ and $i-1$. Match by directed occurrence. The receipt runs at 8 and 21 reverse in full when priority changes. All listed responses spend the available balance above reserve.

Keep one more [comparison at 23](DIRECTIONS.md#which-payments-are-compared). Follow the first subsequent payments from receipt $K=42+2s$ of 19 (between triples $T=82+4s$ and $T+1$ for shift $s$) through $8,3,10$ to 23. This arrival from 10 exchanges order with one from 40. Its sender is downstream of $K$. No date is used to find either test.

## What transfers

Use the [unit laboratory](DIRECTIONS.md#the-two-differences-have-opposite-signs), fixed supported positions, direct light and the same direction $n$ on both priorities. The phase $u=t-n\cdot x$ advances by $\delta_{il}=1+n\cdot(x_i-x_l)$ on a direct flight. This lies in $[0,2]$. The two directions of an edge sum to two. The subscript on a station denotes its identity.

* **Nominal calibration.** Take any flat fit of the specified books, using regular funded sponsors, fixed positive handling and recovery at each worker, and a constant delay $\rho_{il}\ge0$ between arrival and registration on each directed link. In this fit the aggregate directed delay is $1+\rho_{il}$. Handling starts at registration. Require the [eager service and grant rules](PLANE.md#two-timing-accounts-of-the-same-books). We allow the nominal timer settings, periods and starts to be calibrated jointly with the delays. Adding a delay to an already fixed fit need not preserve it.
* **Alternative.** Keep these numbers, including the delays in proper units and both sponsor periods in proper units. Each worker timer can use either proper or pilot time, with its choice fixed through the book. Keep the same opening, sponsor starts, local grants, priority rule and initial readiness. Priority leaves all dates unchanged, reversing only the order of simultaneous registrations. Use the [positive profile][fit] across all sites, with onset after opening and the initial grants, before actual receipt $K$. Put $S'=1/F$, with $S(u)=u$ up to onset. Thus $0<S'\le1$ is nonincreasing. At each site $S$ measures proper time up to a constant. Require the profile to be on its linear tail $F'=b>0$ by triple $j-3$ of 19. For example, when centred at $K$ with half-width at most one sponsor period, this follows because $j-3\ge T+2$ and $K$ precedes triple $T+1$.
* On both accounts use the same signed histories through the comparisons. We require no transfer across distinct purchase settings. Each pair is a separate test of the two accounts.

Write $P$ for 19's period, $h_i$ for handling and $w_i$ for recovery. The earlier [calibration from returns](README.md#three-earlier-returns-calibrate-the-fourth) with the aggregate delays gives
$$
 w_8\le P,\qquad 2w_{21}\le3P,\qquad
 P=2+\rho_{8,21}+\rho_{21,8}+h_8+h_{21}>2 .
$$
The [earlier threshold comparisons](MENU.md#what-follows-for-the-clocks) give the same bounds on the separate menu. In particular we do not require 8 to take a whole period to recover.

## How the dates can change

Write dates in $S$ units in the alternative and in $u$ units in the nominal fit, marked by a superscript zero. Sponsor issues keep exactly their nominal dates. For an actual emission at date $v$ the registered date is
$$
 v+\delta+\rho-L_\delta(v),\qquad
 L_\delta(v)=\int_{S^{-1}(v)}^{S^{-1}(v)+\delta}(1-S'(u))\,du .
$$
The loss $L_\delta$ lies in $[0,\delta]$ and is nondecreasing. The arrival map is increasing. A proper wait adds exactly its stated duration. A pilot wait of length $h$ adds $h-L_h(v)$. Taking the later of two eligibility dates preserves upper bounds, so no event has a date greater than its nominal one by the [book induction](PLANE.md#why-the-ordering-changes). The constant delay adds the same amount in both accounts.

Let $A_i$ be the registration at 8 of triple $i$ and $X_i$ the response of 8. Put $\delta_s=\delta_{19,8}$. Then $A_i^0$ increases by $P$ each time and $A_i-A_i^0$ decreases weakly within $[-\delta_s,0]$. Also $X_i^0=A_i^0+h_8$. We claim
$$
 X_i-X_i^0\quad\text{is nonpositive and nonincreasing.} \tag{1}
$$
Indeed the handling deadline relative to $X_i^0$ is $A_i-A_i^0$ minus the loss, if any, on handling. It is nonincreasing. Recovery relative to $X_i^0$ gives the preceding response difference minus $P-w_8$ and any recovery loss. Neither deadline exceeds the preceding response difference. Initially 8 is ready. This proves (1).

## Comparing growth on the linear tail

Use $R(v)=e^{bv}$ for a date $v$ in proper units. Since $d\log F/dS=b$ on the tail, $R(S(u))$ is a constant positive multiple of $F(u)$. A direct flight adds $c\delta$ to $R$ for one common $c>0$. A pilot wait adds $ch$. A proper wait $h$ multiplies $R$ by $e^{bh}$. These are affine maps with positive slopes. Arrival after a constant proper registration delay is the flight followed by that multiplication.

Put $Z_i=R(A_i^0)$ and $Y_i=R(A_i)$. On the sponsor link the registered date in these coordinates is
$$
 Y_i=e^{-b\delta_s} Z_i+c\delta_s e^{b\rho_{19,8}}. \tag{2}
$$
Indeed the emission date is $A_i^0-\delta_s-\rho_{19,8}$. For 8's responses, (1) implies that $R(X_i)/R(X_i^0)$ decreases weakly and is at most one. Consequently
$$
 R(X_l)-R(X_k)\le R(X_l^0)-R(X_k^0)\qquad(l>k). \tag{3}
$$

At 21 the return received alongside triple $i$ is the latest of three possible dates. Unroll the two responses in the table as in [the return equation](README.md#what-the-dates-mean). The first two paths start at 8's responses to $i-1$ or $i-3$. Each has both flights, both registration delays and handling at 21. The second additionally has one recovery at 21. The third path starts at the departure from 21 paying 8 at index $i-4$, takes two recoveries, and includes the final delivery to 8. All maps are increasing, so we may apply them to each candidate before taking the maximum.

For the first two paths write $B_i^{(q)}$ for the candidate registered date at 8 **in R coordinates**, with $q=1,3$. For each $q$ the affine map from $R(X_{i-q})$ is identical at $j,J$. Its slope is the product of the wait multipliers. With $\eta_h,\eta_w$ equal to one for proper and zero for pilot timing at 21,
$$
 \sigma_q=\exp\left(b[\rho_{8,21}+\rho_{21,8}
             +\eta_h h_{21}+\mathbf 1_{q=3}\eta_w w_{21}]\right).
$$
Flight and pilot increments affect only the intercept. By (3) and $X_{i-q}^0=A_i^0-qP+h_8$,
$$
 \frac{B_J^{(q)}-B_j^{(q)}}{Z_J-Z_j}
 \le \sigma_q e^{b(h_8-qP)}
 \le\begin{cases}
 e^{-2b},&q=1,\\
 e^{-2b+b(w_{21}-2P)},&q=3 .
 \end{cases} \tag{4}
$$
Here the two direct phase increments sum to two. This is where the transferred calibration cancels the unknown delays.

The third path cannot set the date at $J$. Its registered date in proper units is at most $A_j+2w_{21}$, since a later departure on the same link loses at least as much as the earlier one. Yet
$$
 A_J-A_j\ge4P-\delta_s>3P\ge2w_{21}.
$$

At the first tie both $B_j^{(q)}\le Y_j$. At the second one of the two candidates must equal $Y_J$. Equations (2) and (4) require $e^{-b\delta_s}\le e^{-2b}$. Thus $\delta_s=2$.

## The remaining direction and a quantitative bound

Write $y=n\cdot(x_{19}-x_8)$ and $x=n\cdot(x_{21}-x_8)$. Then $\delta_s=1+y$ and $x^2+y^2\le1$. If $\delta_s=2$, the direct signal from 40 to 23 has phase increment $1-y=0$, while that from 10 has increment $1-x=1$. The sponsor keeps its nominal date through registration and the worker loses a strictly positive amount after $K$. This contradicts the reversal at 23.

More generally let $S'\le1-r$ from $K$ onward with $0<r<1$. Compare the proper registration date of the sponsor minus that of the worker at each receiver. Keep the input history through the tested departures and the earlier tie at $j$. If a required earlier order fails, it already distinguishes the accounts.

* At 23 the sponsor loses at most $1-y$ and the worker at least $r(1-x)$. If $1-y\le r/8$, then $|x|\le1/2$, so the sponsor is late by at least $3r/8$.
* Otherwise let $W$ be the worker's final registered R coordinate at 8. By (4), the first two candidates fall below $Y_J$ by a fraction of $Y_J$ at least
  $$
  d=(e^{-b\delta_s}-e^{-2b})(1-e^{-4bP}),
  $$
  using $Y_J\le Z_J$. The third falls short by at least $1-e^{-b(P-\delta_s)}\ge d$, since $P>2$. Hence $(Y_J-W)/Y_J\ge d$. The proper gap is at least $-\log(1-d)/b\ge d/b$.

In every direction at least one sponsor is therefore late by at least
$$
 \boxed{\frac{r}{8}e^{-2b}(1-e^{-4bP})>0}
$$
in the chosen proper units. The second case uses $e^{b(1-y)}-1\ge b(1-y)$. This size is conditional on $r,b,P$, exact earlier coincidences and the transferred timers. No value of the beam strength is measured here. A detector changing its latency, a change of calibration, phase-controlled sponsors or an ideal flat traffic model remain alternatives.

Run **python3 -IBS static.py** here. The [checks](static.py) read all 496 priority pairs, audit the late returns and the comparison at 23, and exercise the two slopes and a varying-delay control with rational arithmetic.

[fit]: ../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/FIT.md
