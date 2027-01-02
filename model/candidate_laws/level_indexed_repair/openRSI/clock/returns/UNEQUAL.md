# Two repeated comparisons with unknown distances

**2a and 2b · Level 202, seed 1486.** Can a different placement of the laboratories restore the two proper clocks? Allow arbitrary positive reciprocal optical lengths, a separate constant registration delay on each direction and a separate handling time at each receiver. Keep the calibrated sum of these three times equal to half a period. **No placement reproduces the observed orders** with the positive plane across the laboratory, both sponsors and the workers using proper timers. Two late repetitions suffice. The proof never compares an independently stamped first arrival with a registration.

This varies the [fixed-delay test](STATIC.md) in a different way. That test allows wider choices of timers on unit links. Here the half-period calibration and the recovery period are supplied, along with the interpretation of a priority reversal as a tie. The [varying-delay account](ECHO.md) remains possible.

## The events to compare

Use [the three original panels](README.md#paid-comparisons) and [the separate purchase thresholds](MENU.md). Use each pair of priorities separately. Let i be 194 and then 198 on the first panels, 196 and then 200 on the threshold panel. At 8, use the intake containing triple i of 19. At 23 use the intake containing triple $m=i-2$ of 40. The following table describes **both** repetitions. The group numbers count responses locally at 21 and 38, starting at one. Let j be the response at 21 paying 8 in the comparison at 8 and z the response at 38 paying 23 in the comparison at 23.

| Worker | Response | Matched input from | Payment used next | Nominal date relative to triple i |
|---|---|---|---|---:|
| 21 | $j-2$ | 8 responding to $i-5$ | 8, with triple $i-4$ | $-4L$ |
| 21 | $j-1$ | 8 responding to $i-3$ | 38 | $-2L$ |
| 21 | j | 8 responding to $i-1$ and 38 at $z+1$ | 8, with triple i | 0 |
| 38 | $z-1$ | 23 responding to $m-3$ | earlier recovery anchor | $-7L$ |
| 38 | z | 21 at $j-1$ | 23, with triple m | $-3L$ |
| 38 | $z+1$ | 23 responding to m | 21, with the payment from 8 | $-L$ |

The [reader](unequal.py) follows each directed payment by occurrence on all 496 priority pairs. It checks both sponsor-indexed intakes, their reversed priority orders, the local balances at 21 and 38, and the intervening payments. Unlisted payers can join a listed intake. At 23 an earlier backlog is allowed. We will only need an upper bound on the time of its response.

## What is held fixed

Use the [nominal schedule][chart] in units with period $P=2L$ and starts at 0 and L for 19 and 40 respectively. The original choice is $P=4$. At site j take handling $h_j>0$ and recovery P. Write $d_{ij}=d_{ji}>0$ for the light travel time and $\rho_{ij}\ge0$ for the proper wait from first arrival to registration. Assume on working links
$$
 d_{ij}+\rho_{ij}+h_j=L .
$$
Thus a registered intake at j is dated $h_j$ before the end of its handling. This preserves the nominal ready dates of the [published fit][fit] across all splits. Every incoming payment to the same receiver has the same sum. Use the same burst, reserve, grant and recovery rules, with the same contacts when comparing the two accounts. At 8 each nominal response is one period after its predecessor. Observer 23 also has one intake per triple with a response after each except the final intake. If it has credit left from its previous burst, recovery already gives its next nominal date. Together with the matched intakes these give the last column above. For example the date of triple m at 40 relative to triple i is $-3L$. The payment at z ties with that triple, and the previous payment at $z-1$ handles the input from 23 at relative date $-8L$.

Keep one direction and the same positions on both priorities. Use [the supported positive plane](PLANE.md#two-timing-accounts-of-the-same-books). Put $Z_i=n\cdot x_i$ in light travel units, $u=t-Z$, and
$$
 \delta_{ij}=d_{ij}+Z_i-Z_j,\qquad
 0\le\delta_{ij}\le 2d_{ij}<P.
$$
The proof uses only these inequalities and $\delta_{ij}+\delta_{ji}=2d_{ij}$. All waits and periods, including the registration waits, retain their numerical values in **proper** units. Take onset after the opening, both starts and the first response of 8, as for the proposed pulse centred on K with half-width at most one nominal period. Use $S'=1/F$ normalized to $S(u)=u$ before onset. Assume the increasing linear tail $F'=b>0$ covers each of the two comparisons starting with the response of 8 to $i-3$, and the two corresponding sponsor departures. These are far downstream of the marked receipt K. No slope or source intensity is inferred from the tag.

## Which waits can determine the return?

Measure advance by the nominal phase minus S of the actual phase. This is nonnegative by [the timing induction](PLANE.md#why-the-ordering-changes). A proper wait preserves advance. A flight can only increase it, strictly so for a positive phase increment in the tail. Taking the later of handling and recovery preserves the upper bound by the respective nominal dates. The argument applies to each registered payment and uses fixed priority-independent dates.

Both sponsors have zero advance at their departures. At 8 the direct input from 19 advances by a nondecreasing amount over the successive triples, since $1/F$ is nonincreasing. The first response of 8 has zero advance. Every subsequent handling finishes no later than the nominal deadline, while recovery from the previous response finishes **exactly** at the deadline. Thus the advance stays zero at every response of 8.

At either tie with a sponsor, the registration advance is less than P since it is at most the phase increment of that one flight. Trace the worker payment back. Each step using recovery with a nominal gap of $2P$ would already put the response at least P ahead. No later proper wait or flight on that path can undo this. Therefore:

* At j the response at 21 is set by its input from 8, which is simultaneous with its input from 38.
* At z the response at 38 is set by its input from 21, and at $j-1$ that response at 21 is set by its input from 8.

Indeed each of those three responses follows the previous one at that worker by $4L=2P$ in the table. The response at $z+1$ will require a separate comparison.

## The first tie fixes an orientation

On the linear tail take $R=\exp(bS)$ with the same positive scaling at every site, chosen so that a flight adds $\delta_{ij}$. This is possible because $\exp(bS)$ is proportional to F there. A proper wait w multiplies R by $\exp(bw)$. Normalize against the same exponential of the **nominal** phase at the endpoint. In particular a sequence ending at nominal coordinate X, from an emitter with advance $\Delta_0$, gives an actual coordinate
$$
 e^{-b(\Delta_0+\sum\delta)}X+
 \sum_{\text{flights }k}\delta_k\exp(bW_k),
$$
where $W_k$ is the sum of the waits after flight k on that sequence. The formula uses an affine function of X in the same units at each repetition. It follows by composing additions and multiplications.

Write $A=\delta_{19,8}$, $\ell=d_{8,21}$ and $c=\delta_{8,21}$. For both i the direct payment and the path $8\to21\to8$ agree at registration. Two distinct nominal endpoint dates force equal slopes and equal constant terms. Hence
$$
 A=2\ell,\qquad
 A e^{b\rho_{19,8}}=
 \big[c\, e^{b(\rho_{8,21}+h_{21})}+2\ell-c\big]e^{b\rho_{21,8}} .
$$

Since $A\le 2d_{19,8}$, $d_{19,8}\ge\ell$, so $\rho_{19,8}\le\rho_{21,8}$. The left side is at most $2\ell e^{b\rho_{21,8}}$ and the right side at least that much. Equality forces $c=0$ and $d_{19,8}=\ell$. Allow even coincident nonadjacent sites.

## The second tie is impossible

Since $c=0$, the input from 8 at j has no advance. Its simultaneous partner from 38 has none either. Thus $\delta_{38,21}=0$ and the payment at $z+1$ leaves without advance. Write $p=d_{23,38}$ and $q=d_{21,38}$. The earlier payment at z did advance strictly, because its incoming flight from 21 has increment $2q>0$. The recovery period after z would preserve that strict advance. To have zero advance the response at $z+1$ must therefore be set by handling the payment from 23. This forces $\delta_{23,38}=0$. No equality of clocks at 23 was assumed.

The second tie compares $40\to23$ with $8\to21\to38\to23$. The latter has successive increments $0,2q,2p$. Putting $B=\delta_{40,23}$ and again comparing both repetitions gives
$$
 B=2(p+q),\qquad
 (p+q)e^{b\rho_{40,23}}
 =\big[p+q e^{b(\rho_{21,38}+h_{38})}\big] e^{b\rho_{38,23}} .
$$
But $d_{40,23}\ge p+q$ implies $\rho_{40,23}\le\rho_{38,23}-q$. The left side is strictly smaller than the right.

Thus changing the split between flight and a constant proper registration delay cannot save this clock interpretation while the half-period sums transfer. Freeing those sums, allowing variable registration, or using pilot control changes the test. This exclusion by itself gives no absolute flight length or gravitational coupling.

[The flight-time ceiling](FLIGHT.md) gives a conditional upper bound for the 21 to 38 link if the variation of the proper waits is bounded.

Run **python3 -IBS unequal.py** here. The replay checks the comparisons and elementary constant-term controls. The argument above covers the continuous parameters.

[chart]: ../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/PREDICTION.md
[fit]: ../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/FIT.md
