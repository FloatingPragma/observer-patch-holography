# A light pulse and a coasting probe between 19 and 40

**2a and 2b · OW-26 and OW-27 · bounded opening 1486.** At 312 send from 19 to 40. At 728 reverse direction. Make the same two measurements on each trip. How much later does a freely moving probe arrive than a light pulse sent with it? Which way does a second probe initially move if released from rest at the sender?

**Which purchases constrain the clocks?** The 0.6 test below uses only 312 and 728. [Adding 208 and 832](SCAN.md) already rules out two successful crossings at that speed. Across all eleven purchases use the [0.8 test](SCAN.md#a-flight-test-allowed-across-the-entire-scan).

**Prediction for a launch at 0.6 times light speed.** Suppose both radial probes reach the receiver with nonzero speed. With the clocks and spherical vacuum assumptions below, **each** crossing must take more than **0.00158 light times longer** than in a flat, uniformly accelerating laboratory with the same rate ratio. At each sender the released probe initially accelerates back against the launch direction. Both signs and a lower bound on each magnitude follow without a fit to a release. An [independent calculation](COAST.md) gives the sharp threshold speed for two successful radial crossings.

[Measured books](FRONTS.md) · [Three clocks and the two end rates](README.md) · [Stationary comparison with waits](ENVELOPE.md) · [Exact checks and controls](transit.py)

## Two preparations, one calibration

Use command, route and shift zero on the first lap. Buy X at 3 and the remaining 1040−X at 10 together after clearance. Compare within one priority and repeat at the other. The [replay](transit.py) checks the signed books, receipts and alternating links on the [archive](fronts.json.gz).

| X | Sender | Receiver | Sender receipts | Receiver receipts | Alternating links |
|---:|---:|---:|---:|---:|---:|
| 312 | 19 | 40 | 132 | 180 | 88 |
| 728 | 40 | 19 | 132 | 180 | 88 |

On each exposure take the ratio R of the receiver's proper duration to the sender's. Require both stations to cover the same stationary interval within that exposure. Assume each station's duration equals its own fixed gain times the square root of its receipt count. The gains may differ. On multiplying the two ratios they cancel.

```math
R_{312} R_{728}=q=180/132=15/11.
```

The argument can start instead with that **measured** rate product. Counts alone do not force the clock rule. An equal-rate calibration fits the order on the two [93-receipt prefixes](ENVELOPE.md). The signed receipts allow waits. Treating all the carried marks as immediate pulse records [already fails](PILOTS.md) at this contrast. The following launches require additional apparatus.

## A protocol on the two local clocks

Use light-speed units. At the receiver send three identified light requests at local offsets $0,\Delta,4\Delta$. At the sender record each request, reflect it immediately and launch the free massive probe with the reflection. Measure launch speed locally. Record the return of the light and the arrival speed and time of the matching probe at the receiver. Use independent noninteracting copies or separated launches on a steady path.

* Check that the first interval divided by the total span is $1/4$ on all four lists, requests, launches, light returns and probe arrivals. Both receiver return spans should equal the request span. The ratio of the request span to the launch span measures R. Compare clocks in calibrated common units. These checks can falsify steady transfer. Three matches cannot establish stationarity between the samples.
* Let L be half the light round trip on the receiver's clock and let d be the gap between light and probe arrivals. With direct radial travel, reciprocity and immediate reflection, the probe time in light times is $T=1+d/L$. It needs no synchronization between stations. The three estimates should agree.
* A delay at just the middle launch can break the fraction. A constant turnaround preserves all fractions and enlarges the apparent L. Check handling locally and correct it in the receiver's units or bound it before using T. A missed arrival cannot by itself prove a turning point. In particular a detector failure is another explanation.

## Flight and redshift

First take a static radial line with proper length coordinate s increasing toward the receiver, lapse F and line element $-F^2 dt^2+ds^2$. The time parameter expresses stationarity. The two clocks measure their own proper intervals. Thus $R=F_{\rm rec}/F_{\rm send}$. A free probe has conserved energy per unit rest mass $F^2 dt/d\tau=F\gamma$, by differentiating the geodesic Lagrangian with respect to the cyclic time velocity. Here $\gamma$ is its local Lorentz factor. See also the [geodesic conservation laws](https://www.damtp.cam.ac.uk/user/hsr1000/lecturenotes_2012.pdf#page=142).

At launch $v=3/5$ and $\Gamma=5/4$. At reception $\gamma=\Gamma/R$. A successful crossing with speed left over requires $R\lt\Gamma$. Hence **both** trips obey

```math
12/11=q/\Gamma<R<\Gamma=5/4 .
```

One rate measurement predicts the other and both arrival speeds. Both trips go uphill in lapse. Neither the size nor the sign of a mass change was used.

Let $J=\int ds/F$ and let x be the fraction of that optical length travelled. Set $u(x)=\log(F/F_{\rm send})$. A light ray takes parameter time J. Dividing the optical length element by the local speed of the probe gives

```math
T=\int_0^1 f(u(x))\,dx,\qquad f(y)=(1-e^{2y}/\Gamma^2)^{-1/2},\qquad L=F_{\rm rec}J .
```

**Flat control.** In the flat accelerating frame take $F=1+cs$ with constant slope c and choose the length to give R. This is a flat radial metric, as seen by the Minkowski coordinates $(c^{-1}+s)(\sinh(ct),\cosh(ct))$. It gives $u(x)=x\log R$. The predicted flight time is

```math
T_0(R)=\frac{\operatorname{arcosh}\Gamma-\operatorname{arcosh}(\Gamma/R)}{\log R}.
```

Integration follows by differentiating $\operatorname{arcosh}(\Gamma e^{-y})$. A separate acceleration in each preparation, with its direction reversed when necessary, can fit both rate ratios and arrival speeds. Given R and L in one trial, choose $c=R\log R/L$. The flat comparison leaves no freedom in T. This control concerns straight travel along the acceleration axis. Allowing variable acceleration, forces or detours changes the test.

## A uniform separation from that control

Use the [static spherical band](RELEASE.md#what-must-be-true-of-the-records). Both trials use the same two fixed radii and the same real $\lambda$. In each trial $F^2=1-2M/r-\lambda r^2\gt0$, with its own $M\ge0$, and $ds=|dr|/F$. Each crossing follows the same radial line as its reference pulse. Put the inner radius at one by a choice of length units and denote the outer radius by k. Label the outward trial A and the inward trial B. Both assignments to the two preparations are allowed.

**The two successes constrain the geometry.** Write $W=rF^2$. Since $R_A\gt1$, the difference $W(k)-W(1)$ is positive in A. It has the same value in B because M drops out. Hence $k\gt t=R_B^2\gt b=(12/11)^2$. Rearranging the B endpoint ratio gives

```math
\lambda(tk^2-1)=t-1+2M_B(1-t/k)\ge t-1 .
```

Thus $\lambda\gt0$ is forced within this model. In particular

```math
\lambda(k-1)^2\ge\frac{(t-1)(k-1)^2}{tk^2-1}>\frac{(t-1)^2}{t^2+t+1}>\frac{(b-1)^2}{b^2+b+1}.
```

The first fraction increases with k above t and the second increases with t above one.

**The interior of each flight matters.** The squared lapse is concave in r, so its minimum is at launch. Its maximum is at most one and strictly below $\Gamma^2 F_{\rm send}^2$ for a crossing. Equality at an interior maximum would stop the probe there. Since $J\ge(k-1)/F_{\max}^2$, differentiating in optical fraction gives on each trial

```math
u'(x)=\pm J(M/r^2-\lambda r),\qquad u''(x)=-J^2F^2(2M/r^3+\lambda)<-\kappa,\qquad \kappa=\frac{(b-1)^2}{\Gamma^2(b^2+b+1)}=\frac{8464}{1320025}.
```

Indeed $J^2 F^2\ge(k-1)^2 F_{\min}^2/F_{\max}^4\gt(k-1)^2/\Gamma^2$. The sign in the first derivative follows the flight direction. Comparison with the parabola having the same endpoints gives

```math
u(x)>x\log R+\tfrac12\kappa x(1-x)\qquad(0<x<1).
```

Throughout that interval $f'(u)\ge f'(0)=80/27$. Integration proves the two separate predictions

```math
\boxed{T-T_0(R)>\frac{80\kappa}{27\cdot12}=\frac{33856}{21384405}>0.00158.}
```

**If only the rate product is known**, convexity of f implies that $T_0$ is convex in $\log R$ by its integral formula. The mean of the two measured T values must exceed $T_0(\sqrt q)+80\kappa/324\gt2.06498$. This pooled inequality need not exclude an asymmetric flat comparison. Use each measured R for the individual test. With uncertainty use the largest allowed $T_0$ for the flat upper prediction, and the smallest allowed $T_0$ plus the separation for the spherical lower prediction. The launch speeds and rate product in these constants are exact. If their calibrations vary, bound the formulas again over the allowed values.

**A release at each sender.** Let $A_{\rm back}$ be the initial proper-range acceleration against the flight direction of a body released locally from rest, using the sender's proper time. In the static line element its value is $d\log F/ds$ at launch, by the radial geodesic equation at zero speed. With $L_s=F_{\rm send}J$ the sender's half round trip,

```math
L_s A_{\rm back}=u'(0)>\log R+\kappa/2>\log(12/11)+\kappa/2>0.09021 .
```

The two launches therefore require opposite radial signs on the two releases, one at each sender. If the [prefix clock assumptions](ENVELOPE.md#a-stronger-prediction-for-a-free-release) hold as well, the complete exposure parameter D satisfies $D/J\gt1025.92$ for each trial. The sender's duration times its backward acceleration then exceeds **92.55**, using the logarithmic bound before rounding. This is the product of an initial acceleration and a duration. It is not a final speed.

**Existence check.** Take $k=2$, $\lambda=4/49$, $M_A=312/931$ and $M_B=0$ in inner-radius units. Both squared ratios equal $15/11$. The A lapse has its maximum at $r^3=78/19$ and the B maximum is at one. The [reader](transit.py) checks strictly positive passage margins. Equal station gains realize these rate ratios. The overall time scale is free. This example concerns the two stationary exposures, with no fit to other purchases.

## Predicting a bearing and a clock reading on the same messages

For a separate oblique test use resolved receiving marks on the same stationary shells with matched radial frames. Register the actual receivers and their clock calibration. An oblique trajectory need not hit the receiver of a radial pulse. Keep the two radii and exposures fixed. Send a train of three identical free probes at launch speed $3/5$ on one repeatable oblique path in each trial. Check the same interval fraction at emission and reception. The receiver's span divided by the emitter's must equal R for that trial, since stationarity gives the same propagation interval to each copy.

Write s and S here for the absolute sines of the launch and arrival angles to the radial line. The azimuthal geodesic constant is $r^2 d\phi/d\tau=r\sqrt{\gamma^2-1}\sin\theta$ in the orbit plane. Thus

```math
\frac{S_X}{s_X}=\frac{r_{\rm send}}{r_{\rm rec}}\sqrt{\frac{\Gamma^2-1}{\Gamma^2/R_X^2-1}},\qquad \frac{S_{312}S_{728}}{s_{312}s_{728}}\ge\frac{\Gamma^2-1}{\Gamma^2/q-1}=\frac{27}{7}.
```

The radii cancel. The two arrival Lorentz factors have fixed product $\Gamma^2/q$, so the arithmetic mean inequality bounds the product of their squared momenta from above. **Reserve the second arrival span and bearing.** From the first train's span ratio infer $R_{728}=q/R_{312}$, and from its bearing ratio eliminate the radius ratio in the first equation. Both readings on the second train are now predicted. Two successful trains with both launch sines at least 0.51 are impossible. This compares local directions, without identifying their change with a total deflection relative to a distant star. The radial flight-time formula above applies only to the radial test.

**Scope.** The records establish counts, signed comparisons and order. Neither moving probes nor the proposed elapsed times have been measured on these records. Successful transmission would test a force-free trajectory and a clock calibration under the specified geometric assumptions. A measured delay excess would reject the stated flat control. It could also arise from other geometries or a nongeodesic trajectory. No mass per purchase, Newton constant, unique metric or autonomous probe has been derived here. [Related reconstruction from oblique tracks](../../switch/OBLIQUE.md)

Run **python3 -IBS transit.py** here. The dates in its timing controls are constructed examples, separate from the receipt archive.
