# Can light directions calibrate the clocks?

**2a and 2b · OW-26 and OW-27.** In a static spherical vacuum description, two local turns of light and a comparison of bearings leave **at most two** possible ratios of clock rates. If both survive, one more launch separates them. The observers can change positions between trials. No assigned duration per receipt, common start date, known radius, known mass or fixed cosmological term enters the inversion.

On [three of seven actual histories](SEVEN.md) the proposed conversion of counts into durations needs **three** different ratios. The early records at the two stations coincide. A deterministic reader of just those records cannot supply the requisite optical measurements. The reference law has yet to establish the optical and free-release premises.

[Exact checks](ray_choice.py) · [Paired returns on the same histories](TWO_RETURNS.md) · [Source and clock tests](THREE_REPLIES.md)

## The first distinction in the books

Take rows 1, 2 and 6 of the [seven allocations](SEVEN_PLAN.md). Bounded Level 202 opening 1486, command, shift and route zero, thresholds 113 and 118. Repeat 104 purchases without resetting, comparing within priority. Both priorities give the same test. Use the signed books of 19 and 3, their own grants and all the endpoint marks available after each intake. At 19 read the incoming mark of 40. At 3 read both components at the end of each two-receipt intake. The selected component in the table is 40's. Receipt numbers run from first clearance on each local clock.

| Row | Mark at 19 on receipts 11, 12, 15 | Mark at 3 on receipts 20, 22, 28 | Receipts R per purchase at 40 | Required weight at 3 |
|---|---|---|---:|---:|
| 1 | 129, 132, 135 | 129, 132, 135 | 150 | 4136/8 |
| 2 | 129, 132, 132 | 129, 132, 132 | 147 | 4081/8 |
| 6 | 129, 129, 129 | 129, 129, 129 | 144 | 4026/8 |

The [signed histories](seven.json.gz) and [committed readings](news.json.gz) give the same **entire input** through 11 at 19 and 20 at 3. The replay checks every pair of prefixes through 15 and 28. These are separate local cuts. No simultaneity is required. A grant at another station, the internal timing of an intake, an additional detector or a later comparison could supply information outside this test.

On the [proposed stationary comparison](PAID_REPORT.md#why-all-eight-clocks-are-constrained) the squared proper duration ratio of 3 to 19 must be proportional to $(21\cdot198+55R)/(24\cdot198)$ with fixed gains. Even if each trial has its own source, radii and vacuum term, the optical inversion below excludes deriving all three rates from one set of readings. For relative errors bounded by e on the ratios, one of two answers would have to cover two targets. The closest targets already need

$$
e\ \ge\ \frac{\sqrt{4136/4081}-1}{\sqrt{4136/4081}+1}>0.003346.
$$

If there is only one optical solution, replace 4136/4081 by 188/183, giving $e>0.006738$. These are errors on the predicted rates. Optical errors must be propagated separately. By 12 at 19 or 22 at 3, row 6 separates. Until 15 at 19 or 28 at 3 the other two still coincide. For them a common exact reading could only work on the two-solution branch below. Learning the trial label later supplies no physical bearing.

## Invert the two local readings

Name the inner and outer stations A and B. These roles can be either way around. In one trial let $r$ denote areal radius, $d\ell$ proper radial distance, $h=\partial_\ell\log r$, and use local light speed one. Use a supported stationary comparison on a connected [spherical vacuum band](../../../experiments/tidal_shape/BAND.md) with

$$
F=dr/d\ell>0,\qquad F^2=1-2M/r-\lambda r^2,\qquad M\ge0 .
$$

The observers' stationary rate ratio is $n=F_B/F_A$. Establish the band separately. Match the same local frames and physical preparation throughout the following tests.

* Each observer measures the initial outward change in radial direction cosine of a [tangent light launch](TANGENT.md#measurements-still-required) per unit local path length and divides by its own measured h. This gives $P=(1-3M/r)/F^2$. The survey and launch require local length ratios and a controlled limit or error bound. Neither uses an absolute radius.
* Match a single nonradial ray crossing both spheres on an outward leg. The sine ratio $s=\sin\theta_B/\sin\theta_A$ relative to the local radial lines is $h_B/h_A$ by the [conserved impact parameter](BEARINGS.md). Check access along the whole route.

Write $q=s^2,\ a=P_A,\ b=qP_B,\ t=r_B/r_A,\ u=1/F_A^2,\ m=M/r_A,\ \chi=\lambda/h_A^2$. Two differences eliminate the source and vacuum scales,

$$
z=3(1-q)-2a+2b=u(1-t^{-2}),\qquad bt^3-a=u(t-1).
$$

Thus z orders the stations. Reverse the input roles and recompute the ratios if z is negative. Equal radii require equal rates and turns. Otherwise solve for $t>1$,

$$
a(2-1/t-1/t^2)+b(t^2+t-2)+3(q-1)=0.
$$

The derivative is $a(t+2)/t^3+b(2t+1)$. Same-sign turns give at most one solution. One zero is harmless, and two zero turns at distinct radii are impossible. The only possible opposite signs are $a<0<b$ because $1-3M/r$ increases for positive M. Then the left side is strictly convex. For every surviving root compute

$$
u=z/(1-t^{-2}),\quad m=(1-a/u)/3,\quad \chi=(u-3+2a)/3,\quad n=st.
$$

Require positive u, nonnegative m, positive squared F throughout and actual passage of the first ray. Keep all roots allowed by the reading intervals.

## A single extra launch resolves the ambiguity

Two roots require $r_A<3M<r_B$. Along the ray the squared radial direction cosine is $1-\sin^2\theta_A\,(h/h_A)^2$. The maximum of $h^2=1/r^2-2M/r^3-\lambda$ occurs at $3M$. Its normalized value is

$$
V=\frac{u}{27m^2}-\chi
=\frac{u^3}{3(u-a)^2}-\frac{u-3+2a}{3}.
$$

At fixed reports $dV/du=a^2(a-3u)/(3(u-a)^3)<0$, while u decreases with t. The larger t has the smaller critical launch sine $1/\sqrt V$. Launch outward with a sine strictly between the two thresholds. For the smaller t the ray crosses the outer sphere. For the larger it turns on the inner side of the maximum and crosses the inner sphere again. Record one of these positive outcomes with matched detectors around the relevant arcs. A missed detection proves neither. Overlapping threshold intervals may leave both alternatives.

**Synthetic control with positive vacuum term.** Both examples give $a=-2916/197,\ b=468/197,\ q=4$. A first ray with launch sine 1/4 reaches B with sine 1/2.

| t | m | $\lambda r_A^2$ | Clock ratio n | Second ray, launch sine 0.45 to 0.47 |
|---|---|---|---:|---|
| 3/2 | 49/111 | 856/8991 | 3 | Crosses B |
| 2 | 266/555 | 79/6660 | 4 | Returns to A |

Allow $10^{-5}$ absolute error independently on a, b and q. The replay brackets each t within $10^{-4}$ by testing the affine equation at all eight input corners at each end of each bracket. Strict convexity excludes further roots. The rate intervals stay within 0.001 of 3 and 4 and the second ray separates them throughout. These numbers illustrate the test. No such angle was recorded in the seven purchases.

## What to predict independently

* For two matched pulses with unchanged propagation and handling, the received spacing at B divided by the emitted spacing at A must be n in like proper units. On the seven trials, compare 3 to 19 in this order, inverting n where necessary. The [two return test](TWO_RETURNS.md) also works with the measured extreme rate contrast replacing its proposed contrast. A spread of delays can be caused by the relay.
* For a fresh ray with launch sine y on a direct outward path, predict the arrival sine $sy$ and the angular sweep $y\int_1^t dx/[F_A x^2\sqrt{1-y^2 F(x)^2/(F_A^2 x^2)}]$, where $F(x)^2=1-2m/x-(\chi/u)x^2$. The radial round-trip duration T after removing any turnaround satisfies $h_A T/2=F_A^2\int_1^t dx/F(x)^2$. These test actual bearings, positions and times.
* For a release from rest at $x=r/r_A$, the predicted initial inward areal acceleration in units of $1/r_A$ is $m/x^2-(\chi/u)x$. After the same vacuum subtraction the mass term is inward and falls as the inverse square. One local h fixes $r_A=F_A/h_A$. With independent energy $E$ identified as the active source in the same units and coupling from [the area response](DUAL_VOLUME.md), test $M=G E$ independently. Inferring E by dividing the optical M by G would make this circular. A [coverage bound](../../../experiments/tidal_shape/registration/sky/MASS.md) alone is weaker.

**Check the vacuum assumption.** For a general smooth static spherical description use the independently measured spatial gradients F and relative radius t. In the notation here the [monotone quantity test](../../../experiments/tidal_shape/RIGIDITY.md#why-the-tests-work) uses $j=1-F^2P$ and reads $s t^2 F_A j_B=F_B j_A$. With both null convergence signs on the entire band this equality forces the vacuum form. Using the fitted F and t in that test supplies no check. Constant lapse and constant $F=4/5$ give the same $P_A=P_B=1$ and $s=1/t$ as flat space. They fail the equality for distinct radii and predict a different sweep. Thus interpreting the optical measurements still needs independent support for the band.

Run `python3 -IBS ray_choice.py` here.
