# Can 21 and 38 be arbitrarily close?

**2a and 2b · Bounded Level 202, seed 1486.** Yes, if two directed registration waits may vary, even while **both directions between 21 and 38 retain fixed proper waits**. Across all 496 priority pairs the eight signed books, grants, sponsor reports and stopped purchases admit the same construction. The links from 8 to 21 and 23 to 38 stay a fixed positive length. The extra wait at any one registration is smaller than twice the optical length $q$ between 21 and 38. Thus no positive tolerance on these two waits alone rules out every sufficiently short $q$.

The [uniform rescaling](../../../experiments/tidal_shape/registration/CROSSINGS.md) preserves every registration when all optical lengths and waits are free. Here we keep the outer arms finite, the earlier orientations and both waits on 21 and 38. With proper clocks and those two fixed waits, [three late payments](TAIL_METER.md) can identify both the slope and the range.

The [constant-wait exclusion](UNEQUAL.md) and the [bound on wait changes][bound] still apply on their stated domains. In particular, a positive correction is necessary at fixed $q>0$ under the earlier ties and handling branches. Here is an explicit way the full books can realize a correction tending to zero. There is also an independent way to put a lower bound on $q$ using proper durations on **existing** contacts.

## Two comparisons for the observers

On each of [the four panels](UNEQUAL.md#the-events-to-compare) identify A, B, C, D by payment occurrence on their directed contacts.

* Early, take the first payment A from 21 to 38, its registration B, the first following payment C from 38 to 21 and its registration D. The [nominal fit][fit] places these four at 4, 5, 10 and 11.
* Late, take the payment from $j-1$ at 21 to $z$ at 38 and the return from $z+1$ at 38 to $j$ at 21 in [each of the two matched comparisons](UNEQUAL.md#the-events-to-compare). Another intake at 38 intervenes. No prompt echo or known reaction time is required.

In common proper units, form

$$
 E=[\tau_{21}(D)-\tau_{21}(A)]-[\tau_{38}(C)-\tau_{38}(B)] .
$$

For the [supported plane](PLANE.md#two-timing-accounts-of-the-same-books), a direct flight adds $\delta_{vw}=d_{vw}+Z_v-Z_w\ge0$ to $u$, where $Z$ is longitudinal position and $d$ is reciprocal optical time. Proper time runs as $S(u)$ up to a constant, with $0<S'\le1$. Thus E is the sum of two increments of S on the flights, plus the two proper registration waits. This follows by expanding the differences. The origins of the clocks and the entire intervening duration at 38 cancel.

Assume both early flights precede onset and $S'\le\gamma<1$ throughout both late flights. The two phase increments sum to $2q$. Hence with fixed registration on this pair, $\Delta=E_{\rm early}-E_{\rm late}$ satisfies

$$
 2(1-\gamma)q\le\Delta<2q .
$$

If the sum of absolute changes in the two waits is bounded by $v$ and the total error on $\Delta$ by $r$, the observations require

$$
 q\ge\max\left(0,\frac{\Delta_{\rm obs}-v-r}{2}\right).
$$

This last bound only needs nonnegative late increments and the early normalization. Compare it with the [independent ceiling](FLIGHT.md) when both sets of premises hold. Alternatively, stamp **first light** at B and D on the early contacts and use those events in E. Then $E_{\rm early}=2q$ directly. This adapts the [return test at 8](ECHO.md) to the length entering the wait bound. The books supply the payment identities. They lack the calibrated durations, confirmation of direct propagation and separate first-light readings.

## A placement with fixed waits on the measured pair

Use the [nominal protocol][chart] with period 4, handling 1, and nominal proper registration wait $1-d$ on every live link. All recovery, handling and sponsor periods are proper. Use the same signed contacts, purchases and priority rule. Keep targeted links isolated, with no additional receivers along the rays. Put $\ell=1/4$, $p=3/8$, $0<q<1/64$ and place supported laboratories on the longitudinal line.

| Observer | 19 | 8 | 21 | 38 | 23 | 10 | 3 | 40 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $Z$ | 0 | $-\ell$ | 0 | $-q$ | $-q-p$ | $-q$ | 0 | $-q$ |

Only non-neighbours coincide. Every live link has positive length $d=|Z_v-Z_w|$. The optical geometry and rules are the same on both priorities. For the positive profile, normalize $S(u)=u$ until onset. Choose onset at $k-1/4$ where $k=4(82+4s)-1$ is the nominal date of the marked receipt K at 19. Take $S'$ positive and nonincreasing, strictly below one after onset, with S invertible throughout the trial. A positive linear tail of F with $S'=1/F$ is allowed. The construction also works for the blank $S(u)=u$. Neither profile is inferred from the records.

Write $t$ for the sender's proper reading with origin chosen so $\tau=S(u)+Z$ at each site. This is a coordinate convention for the proposed fit. At the receiver the first light has proper reading $t+d-g$, where

$$
 g=\delta-\big[S(S^{-1}(t-Z_v)+\delta)-(t-Z_v)\big].
$$

The advance $g$ is zero for $\delta=0$, and $0\le g<\delta$ otherwise. The nominal wait gives registration at $t+1-g$.

* On **3 to 10** add $g$ to the wait. Here $\delta=2q$. This device only needs its calibrated channel and current first arrival. It recovers the emission phase by subtracting $\delta$ from the arrival phase. This is the [local compensation](ECHO.md#an-exact-alternative-for-the-entire-book) in proper units.
* On **38 to 23** take the first light from 40 coincident with or next after the light from 38. Wait $1-p$ from that reference, as on the other two inputs to 23. Below we show this always selects the correct payment and adds less than $2q$.
* Keep all other waits fixed. In particular **21 to 38** receives no compensation.

## Why early intakes do not advance every response

Use the following calendar as a proposed realization and verify eligibility locally. The two sponsors are funded for 200 triples apiece, starting at 0 and 2. The opening payment at 10 or through 3 is before onset. The [reader](collapse.py) checks these facts about the fitted dates and matched books.

1. At 8 all three possible senders have the same position. Inputs issued together register together, earlier than or at their nominal date by less than $2\ell$. At 23, once the reference rule is checked, the common advance is less than $2p$. Each intake contains the sponsor. Nominal intake dates at 8 are $1,5,\ldots,797$, at 23 they are $3,7,\ldots,799$. The first responses at 2 and 4 precede onset. Each subsequent handling finishes by the nominal response, while recovery from the previous issue lasts **until** that response. This also covers backlog at 23. Neither advance reaches one unit, so no intake crosses the preceding burst. The final intake at 23 still has its response due at 800, outside the window.
2. At 38 every intake has a response one nominal unit later. All mixed intakes precede K by at least 14 nominal units. The only input with positive phase increment comes from 21. After K each such intake is solitary, follows a solitary intake from 23 by 4 or 8 nominal units and pays only 23. Inputs from 23 have zero increment and their handling restores the nominal response even if the preceding burst advanced. Therefore the response to 21 advances by $a=0$ for gap 4 and $a=g$ for gap 8. In the first case recovery binds. In the second, handling binds. All payments from 38 to 21 retain their nominal dates. The first intake at 38 is at 5 and the last nominal one at 797.
3. At 23 each payment from 38 has a nominal partner from 40. For their common position $Z=-q$, the proper first-arrival map is $H(t)=S(S^{-1}(t-Z)+2p)+Z_{23}$. Its derivative lies in $(0,1]$ since $S'$ is positive and nonincreasing. Thus 38's light precedes or ties 40's by $H(t)-H(t-a)\in[0,a]$. Successive 40 arrivals are separated by more than $4-2p$. The rule selects the intended partner with an extra wait strictly below $2q$. Any partner from 10 has exactly 40's first arrival.
4. Every remaining uncompensated input outside these three receivers has zero phase increment. The correction on 3 to 10 preserves its nominal registration. All remaining dates in local proper readings are unchanged.

These checks verify the proposed schedule without a circular inference about the 23 and 38 responses. Each registration follows direct arrival, all rules use present or earlier inputs, and the original reserve, thresholds, tie orders and eager spending apply at exactly the same book positions. The cutoff excludes the same next issues. No rate, length or waiting rule here has been measured by the repair law.

At both late comparisons the gap at 38 is **eight**, so on the positive profile $a=g>0$. Removing just the added wait at 23 makes 38 register strictly before 40, contrary to the reversed priority. Similarly at the last paired intake at 10, dropping just its correction puts 3 strictly before 23, contrary to the reversed priority. At the corresponding first paired intake at 10 no correction is needed. These are local controls on the proposed construction.

## If all eight positions must be distinct

There is another construction, now allowing more varying waits. Keep the same bounds on $q,\ell,p$ and use positions

$$
 (Z_{19},Z_8,Z_{21},Z_{38},Z_{23},Z_{10},Z_3,Z_{40})
 =(0,-\ell,-q,-2q,-p,-3q,q,-4q).
$$

At receivers other than 8 and 23 add $g$ to each nominal wait. Only 21 to 38 and 3 to 10 have positive increments, $2q$ and $8q$. This keeps all their registration dates fixed. For 8 and 23 every sender lies above the receiver. With $z$ the sender position, $w$ the receiver position and $t$ the nominal emission reading, regard $g$ as a function of $z$ using $\delta=2(z-w)$. Let $z_*$ be the lowest position among the receiver's three possible senders, even if absent in this intake. Add $g(z)-g(z_*)$ to the nominal wait. This is computable from the first light by the same phase inversion as above. Indeed, with $A=S^{-1}(t-z)$ and $B=A+2(z-w)$,

$$
 \frac{dg}{dz}=1+\frac{S'(B)}{S'(A)}-2S'(B)\in[0,2].
$$

The senders span at most $2q$ at either receiver. The added wait lies in $[0,4q]$, and the common registration advance $g(z_*)$ is below one. The recovery argument in step 1 now preserves **all** issue dates, including those at 38. Every individual correction is at most $8q$. This variant relaxes the fixed waits at 8 as well and does not rely on the earlier orientation inference.

## Replay and limits

Run **python3 -IBS collapse.py** here. The [reader](collapse.py) uses the original archive readers and [nominal forecast][program]. It checks 992 settings, 3,813,504 signed entries, 201,792 sponsor reports and 2,976 stopped purchases. It matches 1,984 late comparisons including both priorities. After K, the isolated 21 intakes at 38 have 1,472 gaps of four and 22,280 gaps of eight. The early departure from 38 to 21 occurs at nominal date 10 in every case. The 1,440 rational channel checks use the identity and two curved test clocks on finite intervals. The inequalities above cover the continuous family.

This result concerns registered payment order on the bounded opening. The variable delays, supported placement, direct light and conversion to common proper units are supplied alternatives. A measurement of $\Delta$ with bounded wait changes or an early pair of first-light stamps would constrain the scale. A connection from the field reading to a source intensity and an independent gravitational prediction on this law remain open.

[bound]: ../../../experiments/tidal_shape/registration/README.md
[fit]: ../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/FIT.md
[chart]: ../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/PREDICTION.md
[program]: ../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/fit.py
