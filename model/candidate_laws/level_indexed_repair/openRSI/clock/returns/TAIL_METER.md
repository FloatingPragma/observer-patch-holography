# A prediction for the last registration between 21 and 38

**2a and 2b · Bounded Level 202, seed 1486.** Suppose 21 and 38 can time their own issues and registered arrivals with stable proper clocks. On the increasing linear tail of the [supported plane](PLANE.md#two-timing-accounts-of-the-same-books), constant registration waits on **just this pair** allow them to infer the tail slope $b$ and the optical length $q$ from already identified payments. They can then predict one more registered arrival on the other clock. They need no known turnaround, shared clock origin, independently stamped first light or supplied direction of propagation. The archived books identify which payments to time. Their receipt counts do not provide the required durations.

## What to record and what to reserve

In each direction use payments **1, 2, 49, 50, 51**, numbered separately on the directed link. The [book comparison](collapse.py) verifies the ordering and model dates across 992 settings. The first two are before the proposed pulse and the last three well after the marked receipt K in the [proposed fit](COLLAPSE.md). Payments 50 and 51 are [the two late comparisons](../../../experiments/tidal_shape/registration/CROSSINGS.md). The timing instrument and placement of the five flights relative to the profile require independent checks.

Take two stationary supported laboratories with reciprocal direct light time $q>0$. In each direction write A for the proper reading at issue and B at registration. Use one constant proper registration wait per direction across all five sends. Allow the two waits to differ. Before onset $S'=1$. In the late window $S'=1/F$ with $F'=b>0$ throughout the relevant flights and between them. As usual a flight adds $\delta=q+Z_{\rm send}-Z_{\rm receive}\ge0$ to the phase, and the two directional increments sum to $2q$.

1. Use early payments 1 and 2 to convert 38 intervals to 21 units. Multiply by the 21 issue interval divided by the corresponding 38 registration interval. Check this with the opposite sends. A fixed wait cancels.
2. In either direction compare the 49 to 50 registration interval with its issue interval. Select a direction showing strict contraction, using 21 to 38 if both do. One must exist. Use payment 51 in that direction to determine $b$.
3. Reserve the **registration of 51 in the other direction**. Use the first early pair of readings and 49 and 50 in each direction to infer $q$. When the reserved issue time is supplied, predict its registration.

These are comparisons within a completed record. The reserved reading is excluded from the inference. No claim about whether a remote observer could receive the data in time to signal the result before that registration is required.

## Determining the slope

Write $A_i,B_i$ for the three late payments in order. In the tail $Y=F/b$ is proportional to $e^{bS}$ and each flight adds $\delta$ to Y. The clock origins and a constant registration multiply these coordinates by constants. Thus for some $m>0$ and $n\ge0$,

$$
 e^{b B_i}=m e^{b A_i}+n.
$$

The intercept is positive exactly when $\delta>0$. The derivative of B with respect to A is $Y/(Y+\delta)$, strictly increasing and below one in that case. Put $h=A_2-A_1$, $k=A_3-A_2$, $a=B_2-B_1$, $c=B_3-B_2$. In the selected direction $0<a<h$, $0<c<k$ and $a/h<c/k$. Divide the two consecutive differences of the exponential equation to obtain

$$
 \frac{1-e^{-ba}}{1-e^{-bh}}\,
 \frac{e^{bk}-1}{e^{bc}-1}=1.
$$

There is exactly one positive solution. For $0<x<y$ the logarithmic derivative of $(1-e^{-bx})/(1-e^{-by})$ is positive because $x/(e^{bx}-1)$ decreases in x. This proves strict increase of the first factor. The logarithmic derivative of the second is positive since $x/(1-e^{-bx})$ increases in x. Their product tends to $ak/(hc)<1$ as $b$ approaches zero and diverges as b grows. This also gives a one-dimensional bracketing procedure.

## Recovering both phase increments

Let $A_0,B_0$ refer to the **first early** payment on the same direction. For $i=1,2$ form

$$
 D_i=(A_i-A_0)-(B_i-B_0),\qquad H_i=e^{-bD_i},\qquad R=e^{-b(A_2-A_1)} .
$$

The early flight adds $\delta$ to S. The late flight adds $b^{-1}\log(1+\delta/Y_i)$, where $Y_i$ is its emission coordinate. The unknown constant registration cancels, so

$$
 H_i=e^{-b\delta}(1+\delta/Y_i),\qquad
 \boxed{\ e^{-b\delta}=\frac{H_2-RH_1}{1-R}\ } .
$$

The second identity uses $Y_1/Y_2=R$. It also works for a flight along the wavefront, when both H values equal one. Each inferred factor must be in $(0,1]$. Take the negative log of their product and divide by $2b$ for $q$ in 21's units. A conversion to the nominal period units is needed to compare with the [wait ceiling](FLIGHT.md). A common change of clock unit rescales $q$ and $b$ inversely.

Finally the withheld registration must obey

$$
 e^{b(B_3-B_1)}=1+
 \frac{e^{b(A_3-A_1)}-1}{e^{b(A_2-A_1)}-1}
 (e^{b(B_2-B_1)}-1).
$$

This includes the zero-increment prediction $B_3-B_1=A_3-A_1$. The prediction tests transfer of the fitted slope and affine relation. It does not test constancy of the wait from the early to the late window. For example, an extra $\log(2)/b$ at **both early registrations** leaves the slope and late prediction unchanged but halves the inferred factor for that direction, increasing the inferred phase increment by $\log(2)/b$. The [first-light comparison](../../../experiments/tidal_shape/registration/CROSSINGS.md) would remove this ambiguity.

Run **python3 -IBS collapse.py** for the archive replay and **python3 -IBS tail_meter.py** for [138 pairs of exact exponential controls](tail_meter.py). The controls include both zero-increment orientations, altered waits and withheld predictions. They use supplied rational values in exponential coordinates. The algebra proves identifiability in the stated exact model. Near zero contraction or at finite resolution, retain all slopes and lengths compatible with the errors. Neither the fitted plane nor its field source is established by the comparison alone.
