# Use a later round trip to check two earlier signals

**2a and 2b · OW-27 calibration · Level-indexed repair v0.1, bounded Level 202, opening 1486.** On a single history, 19 can replace the assumed exposure ceiling in [the payment test](PAID_PAIR.md) with a comparison of four local readings on a different return. It can then predict a frequency change on the reserved payments through 8. Frequency units at the three laboratories can all be different. Observer 8 may wait and use a fresh transmitter.

Use the [eight supported laboratories](MARGIN.md) at distinct positions, steady receipt intervals at 19 and 21, independent early radar $L/P=0.167$, flat through k and convex nondecreasing q. Keep the same clocks and domain. Use direct vacuum light at issue, recording the frequency at **first arrival** before any storage. Assume a stable proper unit at each station for both intervals and frequency. The records supply the payments and their order. The optical measurements, supports, clock hypotheses and range are independent premises.

## Measure on two loops at 19

Use the [bracketed returns](MOTION.md#three-replies) for $j=1$ and $j=67$. Take the first issue from 19 to 8 after receipt j and before the next, then the reply giving receipt $j+1$ at 19. The signed records put the registration at 8 before that reply. The first loop uses directed payments 4 and 2. The other uses one of 131 through 134 on the outward link and 68 on return. The early loop ends before k. The late loop starts after $k+1$. On the same trial identify [the early and late paths from 21 to 19](PAID_PAIR.md#which-readings-to-reserve). Their incoming payments are different from both loop returns.

For a signal from i to h let $p_{ih}$ be the raw receiving frequency divided by the raw emitted frequency. Write $s_i$ for local time units per P, $s_{19}=1$. The [direct ray formula](RECEIVER.md#an-optical-comparison-without-even-a-constant-late-wait) gives
$$
 p_{ih}=\frac{s_i}{s_h}\exp(q(t_{\rm arrival})-q(t_{\rm issue})).
$$
The common phase t is used only for the proof. Each ratio uses the **same** ray at its two ends. No relation is needed between the arrival and the next emission frequencies at 8. In particular multiply the two ratios, never compare the first emission directly to the final arrival.

The early outbound ratio $p^0_{19,8}=1/s_8$ converts elapsed units at 8 to periods of 19. The early loop product must be one. On the late loop measure

* at 19 the duration A from actual issue to first return in P units,
* at 8 the duration B from first arrival to actual reply in its own units,
* the two raw frequency ratios on the two legs.

Put $D=A-p^0_{19,8} B$ and $R=p_{19,8}p_{8,19}$ for this loop. Then
$$
 \boxed{D>0,\qquad \log R/D\ \ge E>E_*>0.0035974123602.}
$$
Indeed D is the sum of the two flight durations in phase units, with the entire hold at 8 subtracted. At least one direction has strictly positive u cost since the sites are distinct. The logarithm of the product sums the increases in q during just those flights. By convexity every slope after time 1 is at least the secant $E=q(1)-q(0)$. The strict lower bound is the [three-path implication](MARGIN.md#lower-bound-from-three-paths). This first prediction needs no exposure ceiling or affine tail.

**A test without the range reading.** Even if L is unknown, $R>1$ excludes a common static geometry with the stations following its time symmetry and the same optical assumptions. For example the [static extension of the planar records](../../../experiments/tidal_shape/registration/sky/NORMAL.md) allows real clock shifts away from the plane. Yet if $N_i$ is the stationary lapse at i, the conserved ray energy for the time symmetry gives $p_{ih}=(s_i/s_h)N_i/N_h$. Thus $R=1$ even for unequal lapses, arbitrary holding times and a new carrier at 8. Conversely, in the supported convex plane with a flat start, an exact $R=1$ and $D>0$ force $E=0$ by the secant inequality alone. They leave transverse curvature and changes after the flights open. A measured excess would also require controls against motion, frequency conversion in transit and drifting standards.

**Independent control.** Repeat the comparison for the last receipt N at 19 with $j=N-1$. The same selection gives a third loop entirely later than both flights used above. Its $\log R_{\rm last}/D_{\rm last}$ must be at least $\log R/D$, since each is a duration-weighted mean of slopes on disjoint flight intervals in time order. Equality holds on one affine tail. Even without the early range this ordering is required by convexity. Use the same unit conversion throughout.

## Reserve two other frequency ratios

If the loop gives $\log R\le0.0036 D$, then $E\le0.0036$. All [clock and direction predictions](PAID_PAIR.md) follow. In particular the raw product $T_0=p_{21,8}p_{8,19}$ on the **early** path from 21 equals $s_{21}$. Divide 21's local period and issue interval by $T_0$ before testing those predictions. This fixes both unit conversions without using the late payment from 21.

Let $T_1$ be the corresponding product on that **late** path. Reserve the two spot ratios forming it. Then
$$
 \boxed{0.001193<\log(T_1/T_0)<0.0012033},
 \qquad 1.001193<T_1/T_0<1.001205 .
$$

To prove this, take $x=0.0036$ and [the flight budgets](PAID_PAIR.md#where-the-precision-comes-from). With $a<0.00035$ and $a-xa^2/2\le f\le a$,
$$
 0.667\le(1+3f+b)/2\le Z<(1+3f+b)/2+0.00000072
 \le0.66735072 .
$$
The two direct flights lie in $[Z,1]$. Their combined duration is at most $1-Z$ and exceeds $1-Z-0.00000073$ since all waits together cost less than that allowance in u and $U'\ge1$. On this interval the concave function $xt-q(t)$ lies between zero and 0.0000045. It can increase and then decrease only once. Thus its **summed signed change** on the two disjoint flights has magnitude below 0.0000045, even with a gap. Subtract that change from x times the combined duration to obtain the stated bounds. No shared oscillator phase or clock origin enters.

The test is attainable. In the [strict calendar construction](MARGIN.md#one-date-for-each-local-record) let the slope of q rise linearly from zero to 0.003599 over the first 0.0001 period, then remain there. Its E exceeds the root. In the construction choose the slack at this E and, if needed, shorten the ramp while keeping E fixed and the new final slope below 0.0036. On the late loop the measured slope equals that final slope.

## Why measuring flight duration matters

No strictly positive uniform lower bound on the **unscaled** physical frequency gain follows from the signed books, steady periods and early range alone. In fact keep the same positions, proper calendars, local units and early ranges while making every gain arbitrarily close to one.

Start with the strict common calendar in [the construction](MARGIN.md#one-date-for-each-local-record), initially with the six extra sites at 21. Transfers into 19 up to receipt k end in the flat part. The issue for receipt $k+1$ follows the registration at 8 from 21 after $m+1$ and therefore starts strictly after onset. So do all later issues into 19 by directed occurrence. Every other link initially has zero u cost. Keep the tiny positive increment on issues after k at 19. Choose the free local dates to avoid exact onset at any issue, possible by a small perturbation on the finite strict graph. At 21, k aligns strictly between receipts $m-1$ and m and the small issue increments can avoid it too.

Separate the six sites so little that every remaining negative-time issue reaches first light before zero. Smooth the corner in q before the earliest positive issue, retaining strictness. Freeze this geometry and these dates. Replace q by $nq$ as n increases. Every available u increment between fixed dates can only increase, so all registrations remain feasible by holding the incoming signals. The flat flights are unchanged. Each positive-time flight starts on an affine part with original slope $\beta>0$. With u cost d and start t its physical frequency ratio is [exactly](SWEEP.md#an-exact-comparison-with-two-first-arrival-readings)
$$
 1+n\beta d\,e^{-nq(t)}\ \longrightarrow\ 1.
$$
This holds jointly for the finite set. The late total flight duration D goes to zero too. A detector resolving the normalized slope can distinguish these alternatives. For finite errors require a strictly positive lower limit on D and check the inequalities over the joint measurement intervals. A frequency measured after an unknown storage conversion can invalidate even the early unit check.

Run **python3 -IBS looplight.py** for [the event selections, rational margins and unit controls](looplight.py). The 496 ordinary settings and six separate grant controls use the same event rule. The synthetic unit changes and the storage control test the calculation. They supply no measured frequencies.
