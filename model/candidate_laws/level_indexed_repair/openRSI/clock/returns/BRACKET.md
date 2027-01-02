# Bounding the entire wait on registered payments

**2a and 2b · Bounded Level 202, seed 1486.** How much time must elapse between the first possible direct arrival and the registered credit? The [scaled laboratory][cross] hides the change of propagation in arbitrarily small *changes* of this wait. Its **absolute** wait can still be bounded from below. No first arrival needs a mark. Use stable proper intervals at two observers, with independent origins and units. These intervals remain a proposed measurement.

[Four of these payments](FOUR.md) already give a sharp positive minimum with a small correction for the unknown clock conversion. The full bracket below uses only short local spans.

## A bracket on each book

Match payments along each directed link by occurrence. Pick $k=2$ for the early comparison and $k=51$ for the late one.

* On 21's book take its issue $A$ to 38 numbered $k$ and the registered receipts $D_-,D_+$ from 38 numbered $k-1,k$.
* On 38's book take its registered receipt $B$ of that issue and its issues $C_-,C_+$ corresponding to those receipts.

Use the two local spans on each book. On 38 compute

$$
 \theta=\frac{B-C_-}{C_+-C_-}.
$$

For $0\le\theta\le1$ write $I(X)=(1-\theta)X_-+\theta X_+$. On 21 compute

$$
 R=I(D)-A .
$$

There is no launch at the interpolated date. We combine two real transfers. In common proper units with site offsets removed, $I(C)=B$ and therefore

$$
 R=(B-A)+I(D-C).
$$

The right side is the sum of one directed interval and a convex average of two reverse intervals. Computing the left side requires neither synchronization nor a conversion of 38's unit into 21's. The unit at 21 must be stable between comparisons.

## An absolute minimum

Use fixed supported locations with reciprocal chart length $q>0$ and direct propagation followed by arbitrary nonnegative proper registration waits $w$. In the plane model write $u=t-Z$ and $S'=1/F$. A flight adds $\delta=q+Z_i-Z_j$ in phase, hence $S(u+\delta)-S(u)$ in proper units after removing offsets. The two directions have nonnegative increments summing to $2q$.

Assume all three early flights are in the flat region, and $S'\le\gamma<1$ on all three late flights. With $W=w_B+I(w_D)$ at each comparison,

$$
 R_0=2q+W_0,\qquad R_1\le 2\gamma q+W_1.
$$

Consequently **one of the three late registrations** must have waited at least

$$
 \boxed{ \frac{(R_1-\gamma R_0)_+}{2} }
$$

in 21's units. Use the lower endpoint for $R_1$ and the upper endpoint for $R_0$ with bounded errors. A cap $M$ on every entire wait also implies $q\ge(R_0-2M)/2$. No assumption of prompt turnaround, constant delays, timer transfer, or a fixed handling branch enters these comparisons.

## What the 992 records say

The [reader](bracket.py) matches each of the six entries on all [four panels](UNEQUAL.md), then checks two assignments of dates. In the [pilot fit][fit], all full signed books agree with the archive. At both brackets the predicted readings are

| Date assignment | $C_- - B$ | $C_+-B$ | $D_- - A$ | $D_+-A$ | $\theta$ | $R$ |
|---|---:|---:|---:|---:|---:|---:|
| Pilot, both comparisons | −11 | 5 | −9 | 7 | 11/16 | 2 |
| Credits, early | −2 | 1 | −2 | 1 | 2/3 | 0 |
| Credits, late, 496 settings | −2 | 1 | −2 | 1 | 2/3 | 0 |
| Credits, late, 496 settings | −2 | 1 | −1 | 2 | 2/3 | 1 |

Credit dates count all receipts so far, including the chosen receipt. The early zero contradicts $q>0$ in the flat region if each observer's credit count is taken as an affine proper clock with its own rate. This complements the [order reversals][cross].

If stable proper readings return the pilot intervals, the minimum becomes **$1-\gamma$**. This is sharp using only the rate bounds. Take $q=1$, equal phase increments one, early rate one and late rate $\gamma$ throughout the chosen flights. Zero early waits and late waits $1-\gamma$ recover every predicted registration. This sharpness example uses constant rates on the two bands. A strictly varying profile may require more.

The three transfers in each comparison suffice even though one reverse payment precedes the forward one. The signed orders select the brackets. The bound holds independently of the pilot fit. Using the numerical prediction requires the indicated spans on independently calibrated proper clocks and the location of each flight relative to onset. The archive supplies no such proper clock.

Run `python3 -IBS bracket.py` here to check the matches, both sets of readings and 54 constant-rate controls.

## A five-payment version

If 38 also keeps its unit stable between the two comparisons, one can omit the first reverse send. Use only $A_0,B_0,C_0,D_0$ of trip 2 before onset. Here $C_0,D_0$ refer to reverse payment **2**. In the late bracket interpolate to the new target

$$
 I(C)=B+\gamma(C_0-B_0)
$$

whenever this lies between $C_-$ and $C_+$. The same weight applied at 21 gives

$$
 I(D)-A-\gamma(D_0-A_0)
 = (B-A)+I(D-C)-\gamma[(B_0-A_0)+(D_0-C_0)]
 \le w_B+I(w_D).
$$

Thus half the positive part again bounds the largest of the late waits from below. The equation uses a common unit in its middle expression only. On pilot dates $C_0-B_0=5$, $D_0-A_0=7$, so $\theta=(11+5\gamma)/16$ is feasible and the lower bound is again $1-\gamma$. The full version can be used without knowing $\gamma$ when selecting the weights.

## Why another purchase cannot measure first light

On the [registered interface][service] a native intake adds the credit, writes the receipt and updates memory together. A mounted one-payment action calls the same intake before returning. An ordinary half-service commits all its intakes before a controller can act. Neither interface provides a query or intervention between the putative optical arrival and registration.

In fact the [scaled construction][cross] preserves an entire class of adaptive experiments. Start with any realizable nominal protocol using unit registered travel on the supported links. Allow controls and observables depending on prior registered histories, interval readings, local timers and random choices. Require all inter-site control messages to use the same channels or have their availability reproduced, and grant no access to in-flight signals, first arrivals or detector occupancy. Assume the detector can hold a message without other local effects until registration.

Scale the chart by any $0<q\le1$, and map every nominal event of date $t$ at site $i$ to its proper date $t-Z_i$. Each link uses the same causal wait function throughout the experiment. At actual emission phase $u$ the required proper wait is

$$
 1-q+\delta-[S(u+\delta)-S(u)].
$$

The receiver can compute it from its arrival phase $u+\delta$ and fixed channel calibration. It is nonnegative and yields precisely the nominal registration after removing the local offset. Couple any random choices. Induct over registered actions and local timer expirations. Identical local histories give identical next decisions, the same deadlines and the same outgoing messages. Every delivery joins the same local intake, so the claim holds for every branch, including stopped trials. This uses a fixed profile and response on the comparison domain. A controller changing the optical profile without giving the receiver that calibration need not be covered.

Thus a bound on the absolute lag is a physically different input from a bound on its change. A measured split still requires an independent detector constraint or an operation to which pre-registration arrival matters. The present test neither identifies first light nor calibrates a source or free trajectory.

[cross]: ../../../experiments/tidal_shape/registration/CROSSINGS.md
[fit]: ../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/FIT.md
[service]: ../../../service.c
