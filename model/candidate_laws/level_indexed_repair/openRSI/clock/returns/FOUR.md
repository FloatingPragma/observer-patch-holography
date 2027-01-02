# Four payments bound the absolute registration wait

**2a and 2b · OW-27 · Bounded Level 202, seed 1486.** Keep just payments **2 and 51 in each direction** between 21 and 38. Under the proposed proper intervals, there is a positive lower bound on the largest late registration wait. The comparison works without a first-light timestamp, known clock-rate ratio, direction, range or turnaround time.

## Which numbers are observed?

Write A for 21's forward issue, B for 38's registration of it, C for 38's reverse issue, and D for 21's registration of that payment. Pair each direction by occurrence number. Use subscript 0 for trip 2 and 1 for trip 51. A later reverse issue need not be a response caused by the forward one.

[The replay](bracket.py) checks the signed books and reproduces these **predicted** intervals in the [pilot calibration](COLLAPSE.md) on all 992 settings.

| Observer | Local comparison | Predicted value |
|---|---|---:|
| 21 | $D_0-A_0$ and $D_1-A_1$ | 7 |
| 38 | $C_0-B_0$ and $C_1-B_1$ | 5 |
| 21 | $A_1-A_0$ | T |
| 38 | $B_1-B_0$ | T |

T is 760 on the 704 original settings and 768 on the 288 shifted controls. The observers' receipt counts give [different intervals](BRACKET.md#what-the-992-records-say). The archive supplies the trial identities and orders. It does not establish the predicted proper readings.

## A bound without matching clock rates

Assume stable affine local readings of proper time, with independent units and origins. In 21's units let $\alpha>0$ be the unknown conversion from 38's intervals. Take reciprocal optical length $q>0$, stationary supported observers and the [plane comparison](BRACKET.md#an-absolute-minimum). The proper rates along both early flights equal 1, and along both late flights are at most $0<\gamma<1$. If x and y are the forward and reverse flight increments in the phase coordinate, the corresponding durations in the common proper coordinate are initially x and y and later at most $\gamma x$ and $\gamma y$. Here $x+y=2q$ and either increment may vanish. Allow arbitrary nonnegative proper waits between arrival and registration. Write M for the larger late wait in 21's units.

For trip j let $F_j$ and $H_j$ be the two directed differences in proper coordinates with site offsets removed. Each equals a flight duration plus a wait. The sum $E_j=F_j+H_j=(D_j-A_j)-\alpha(C_j-B_j)$ needs no common origin. We have

$$
 2M\ge E_1-\gamma E_0,\qquad
 M\ge F_1-F_0=\alpha(B_1-B_0)-(A_1-A_0).
$$

The first inequality uses $E_0\ge x+y$ and $E_1\le\gamma(x+y)+2M$. The second follows because the forward flight cannot get longer. On the displayed readings, both sums equal $7-5\alpha$ and the second inequality gives $\alpha\le1+M/T$. Substituting proves

$$
 \boxed{ M\ge\frac{1-\gamma}{1+5(1-\gamma)/(2T)} } .
$$

At $\gamma=1/2$ and $T=760$, at least one late wait must reach $304/609$ in 21's units. With errors, minimize the maximum of zero and both lower bounds on M over all positive conversions and compatible readings. A measured upper cap below the resulting floor rules out that calibration. No cap is assumed here. A [fifth payment](BRACKET.md#a-five-payment-version) removes the small denominator correction.

## Sharpness and the control with a payment removed

For this test alone let the rate equal 1 in the first band and $\gamma$ in the second. Allow any positive reciprocal length and direction. Let M equal the boxed floor. Choose $\alpha=1+M/T$, $x=0$, $y=7-5\alpha>0$. With no early waits and both late waits M, the directed differences become $0,y$ and $M,y-M$ since $(1-\gamma)y=2M$. This reproduces the entire table, including the long spans. For instance take $A_0=B_0=0$ after offsets, so $A_1=T$ and $B_1=\alpha T$ in common units. This establishes sharpness under the two rate bounds. A specified profile or additional payments can strengthen the result.

Remove **any one** payment and both its endpoints. All remaining intervals are possible with no waiting. Use $\alpha=1$. For the direction whose payment survives in both bands set its phase increment to zero. For the other direction set the increment to 2 if its surviving payment is early, or $2/\gamma$ if late. Choose the relative origin to give zero directed difference on the repeated direction. The other directed difference is then 2. This matches every retained interval because the two predicted directed differences sum to 2 in each band. The test uses only these four transfers and the phase-rate bounds. The construction makes no assertion that the entire eight-observer history still fits with zero waits.

Run `python3 -IBS bracket.py` for the comparison, the sharp cases and all four omissions. These are exact algebra controls. The [adaptive control](BRACKET.md#why-another-purchase-cannot-measure-first-light) explains why a bound on changes in waiting has different consequences.

## Predicting a free echo

**2a and 2b · OW-26 and OW-27.** Keep the two supported observers. Add the [free radar comparison](RADAR.md) near 19 on the same exposure. Use 21's proper time unit throughout, with light speed one and the same early rest frame. An independent cap on both late waits now limits how much the free echo intervals can shrink. We can dispense with a numerical rate bound $\gamma$ and with a date for the end of the pulse.

Assume the early flights are flat as above. From the late issue $A_1$ through the reverse arrival, take the same linear tail $F'=b>0$ with $F\ge1$ in the plane of the radar comparison. The two direct flights occupy **disjoint phase intervals** of lengths x and y. Indeed the first arrival precedes or equals registration at 38, and $B_1<C_1$ there. Along the supported worldline at 38 the phase increases. This argument needs no inference of a causal reply.

The proper flight durations integrate $1/F$ over those intervals. Since the integrand decreases, moving the second interval left against the first can only increase their sum. Starting with $F=1$ gives an upper bound. Thus for a cap $M_*$ on each entire late wait,
$$
 E_1-2M_* \le \int_0^{x+y}\frac{ds}{1+bs}
 \le \frac{\log(1+bE_0)}{b}.
$$
The last step uses nonnegative early waits. Bounding each flight separately from $F=1$ would count the fastest part twice.

For the pilot readings put $z=E_0/2=E_1/2$. The forward change still gives $\alpha\le1+M_*/T$, hence $z\ge z_{\min}=1-5M_*/(2T)$. When $z_{\min}>0$,
$$
 M_*\ge f_b(z)\ge f_b(z_{\min}),\qquad
 f_b(t)=t-\frac{\log(1+2bt)}{2b}=\int_0^t\frac{2bs}{1+2bs}\,ds.
$$
For positive t this increases strictly from zero to t as b goes from zero to infinity. If $0<M_*<z_{\min}$ there is a unique $b_*$ with $f_{b_*}(z_{\min})=M_*$. All compatible slopes obey $b\le b_*$. Zero cap excludes a positive slope. With measurement errors use the inequalities on $E_0,E_1$ and the forward change over all compatible intervals and conversions. This bound need not be sharp for a linear tail.

Release two free observers initially at rest at the same longitudinal position, one at 19 and the other at independently measured transverse distance L. Require the same plane along both worldlines and both complete late round trips, a fixed proper turnaround on the reflector and two distinct tagged sends. By [the free return formula and its window condition](RADAR.md#why-a-finite-echo-carries-the-past-pulse), the ratio R of receive to send intervals at the free sender satisfies
$$
 R\ge\left(\frac{2}{\sqrt{4+(Lb_*)^2}+Lb_*}\right)^4.
$$
This needs an independent conversion of L into 21's units. Neither the conversion of 38's clock nor constancy of its registration waits is required. If the [independent source implication](RADAR.md#the-independent-source-prediction) holds, the same ceiling applies to $\kappa\int T(U,U)\,d\tau_{19}/2$, with the corresponding errors.

**A falsifiable scale check.** Supply $M_*=1/4$ and $L=1$. Both spans give $0.999<z_{\min}<1$. At $b=3/8$, $f_b(z_{\min})>0.999-(4/3)\log(7/4)>1/4$, since the first five terms of the exponential at 0.56 already exceed $7/4$. Hence $b<3/8$. At $R=4/9$ the radar formula requires $bL=1/\sqrt6>3/8$, so **$R>4/9$**. A smaller or equal return ratio would require at least one wait above the cap or failure of another shared premise. In a flat blank the ratio is one. The [exact checks](bracket.py) verify these scales. The signed books alone establish neither the proper intervals and wait cap nor the release, field, geometry and echo measurements.
