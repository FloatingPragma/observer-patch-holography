# Compare two paid signals on the same link

**2a and 2b · OW-27 calibration · Level-indexed repair v0.1, bounded Level 202, opening 1486.** Have 21 record the elapsed time between two outgoing payments to 8. Have 19 do the same at the two corresponding registrations from 8. Even if nobody reads a clock at 8, the proposed calibration predicts the difference to within five millionths of one period P.

Use the [range and clocks of the eight-book test](MARGIN.md), with supported sites, $L/P=0.167$ and an independent bound $E\le x=0.0036$. Allow arbitrary causal delays. Measure intervals in units of P, using independent conversions of local proper units. No comparison needs synchronized origins. The range, exposure bound and clock conditions are **inputs**. The signed records supply the identification and order of the payments. A [flat calibration with a smaller separation](PRIORITY.md) also fits the order.

## Which readings to reserve

Take the two reverse paths through 8, first from receipt $m-2$ at 21 to receipt $k-1$ at 19 and then from $m+1$ to $k+1$. For each, use the first eligible issue from 21 and the first issue to 19 after registration at 8. In all 496 settings and six additional controls the directed ordinals from 21 to 8 are $k/2,k/2+1$, and from 8 to 19 they are $k-1,k+1$. For example, when $k=22$ use issues 11 and 12 at 21 and returns 21 and 23 at 19. The intermediate receipt number can change under the grant control. Match the transfers themselves.

1. Reserve the period ratio Q of 21 to 19 and the interval between the two **actual issues** from 21. With $\Delta_{21}$ this interval and $\Delta_{19}=2$ between the final registrations, the predictions are
$$
 0.6669999998<Q<0.66700073,\qquad
 0.0009985<\Delta_{21}-\Delta_{19}<0.001003 .
$$
2. Use independent early ranges to choose the longer of the two legs, breaking a tie in favor of the first. On that leg compare the interval between issues with the interval between registrations. This time include the proper unit at 8. The prediction is
$$
 \Delta_{\rm send}-\Delta_{\rm register}>0.000446 .
$$
3. If the chosen payment travels on a direct light ray, compare its direction with the independently calibrated 21 to 19 direction. At 21 compare outgoing directions, or at 19 compare the two incoming directions in matched axes. The angle must be **below 0.00296 radians**. This is a bound on alignment. Zero angle is allowed. The timing tests need no identification with first light.

## Where the precision comes from

Use $a,b,f_x,g_x,C_x,Y,X,Z$ from [the three paths](MARGIN.md#lower-bound-from-three-paths) and abbreviate $f=f_x,\ g=g_x,\ C=C_x(a)$. The integral checks at $x=0.0036$ give
$$
 1-2\epsilon<C_x(0)<1,\quad C_x(\lambda)>1.00139,\qquad
 \epsilon=0.00000072 .
$$
Indeed $\int_{0.667+\epsilon}^1 e^{xt}dt<\lambda<\int_{0.667}^1 e^{xt}dt$ and $\int_0^{1.00139/3}e^{xt}dt<\lambda$. Concavity puts C above its endpoint chord. Thus $1-C<2\epsilon$ and
$$
 a\le\lambda\frac{2\epsilon}{0.00139+2\epsilon}<0.00035.
$$
The lower and upper bounds on Q are $(1+b+f)/2$ and $1-g-f$. Their difference is $(1-C)/2$. Use $a-xa^2/2\le f\le a$ to get the claimed Q interval. In particular a period ratio of exactly $2/3$ fails here.

The early path is flat. Since $Y=3X-2Z\ge3f-2+2g$, it has at most $1-C$ time beyond b. On the late path
$$
 0.6668<(1+3f+b)/2\le Z\le1-g ,
 \qquad \int_Z^1 e^{xt}dt-b\le e^x(1-C)/2<\sigma=0.00000073 .
$$
This follows by comparing the two limits on Z. In u units this last budget covers **together** the detour through 8, all waiting and the loss $\int_Z^1(e^{xt}-e^{q(t)})dt$. Indeed the direct u costs of the two legs sum to b plus the excess of their lengths over L. As $U'\ge1$, issue delays in proper units are below $2\epsilon$ early and $\sigma$ late. Therefore the interval between actual issues differs from $3Q$ by an amount in $(-2\epsilon,\sigma)$, proving the first prediction.

On $[Z,1]$ the nonnegative concave function $xt-q(t)$ integrates to at most $\sigma$, by the exponential loss. The interval length is at least $b e^{-x}>0.332$. The triangle under its maximum therefore gives
$$
 0\le xt-q(t)<0.0000045 .
$$

## What happens on the longer leg

Let the longer and shorter lengths be $d\ge e$, with $\eta=d+e-L<\sigma$. The two u costs in the opposite direction sum to $a+\eta$. Thus the direct reverse cost $\phi$ of the long leg is at least $2d-a-\eta\ge L-a-\eta$. Its actual late duration D from issue to registration satisfies $D\ge\phi e^{-x}>0.16604$. The early duration is at least $\phi$ and the late u increment is at most $\phi+\sigma$. Subtracting the two durations cancels the unknown direct cost. Hence
$$
 \Delta_{\rm send}-\Delta_{\rm register}
 \ge \int_{\rm late\ leg}(e^{q(t)}-1)dt-\sigma
 \ge D\big[x(0.6668+D/2)-0.0000045\big]-\sigma>0.000446 .
$$
Finally the fixed spatial triangle gives $1-\cos\alpha=\eta(2e-\eta)/(2Ld)\le\sigma/L$. Direct rays are straight in the conformal coordinates and the conformal factor preserves local angles in supported frames. Use $1-\cos y\ge y^2/2-y^4/24$ at $y=0.00296$ to obtain the angle test.

[Run the payment and bound checks](margin.py) with **python3 -IBS margin.py**. The displayed precision concerns exact premises. With interval data re-evaluate the endpoint tests and all budgets over the allowed inputs before comparing a measurement. An unresolved instrument cannot decide between the alternatives.
