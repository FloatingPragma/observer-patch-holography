# A final echo predicted three ways

**2a and 2b · Level 202, opening 1486.** Under the [supported plane description][fit], one number can be inferred independently from a source measurement at 19 or from late registered payments between 21 and 38. It predicts an echo interval on a freely falling observer’s own clock, even after the pulse has passed and the local curvature is zero. The prediction uses a finite transverse separation. It needs neither local resolution of curvature nor synchronized clock origins.

Release A and B initially at rest in the early laboratory frame, with A at 19 and B a measured transverse radar distance $L>0$ away. Let A send two distinguishable probes to B after the pulse. B returns each with the same proper delay. A measures the two send times and the two receive times. Denote the ratio of receive interval to send interval by $R$. For a positive pulse, the prediction is

$$
 \boxed{R^{-1/4}-R^{1/4}
 = L\,b_{\rm link}
 = \frac{\kappa L}{2}\int_{\rm pulse} T(U,U)\,d\tau_{19}} .
$$

Here U is the **supported** velocity of 19, $b_{\rm link}$ comes from the two distant clocks, and $T(U,U)$ is the independently calibrated local excess energy density on the **same** preparation. With $x=L b_{\rm link}$, the predicted $R$ is $[2/(\sqrt{4+x^2}+x)]^4$. For instance $x=1/\sqrt{2}$ predicts $R=1/4$. This example is a scale check.

**Scope.** The first equality is kinematics in the stated metric with a common plane extending across the laboratories and both free paths. The second needs an additional field-to-curvature implication with a common, independently fixed coupling. The archives locate candidate payments for the timing measurements. They supply neither these proper intervals nor the source and radar readings. The positive result is the finite implication, conditional on those premises.

## Putting the clocks in comparable units

1. In the early flat part, calibrate L on A by half the round trip with immediate return or with independently removed turnaround. Check initial rest, no longitudinal offset and transverse orientation by independent ranging and bearings. Retain A’s unit across release. The same unit can be compared locally with 19’s before release.
2. Check units across 19, 8, 21 and 38. Identify the **first two** issues on each directed link along this chain and their respective registrations. For a stationary pair with fixed direct transit and fixed registration delay in this early window, the issue and registration intervals represent the same proper duration. The ratio of their numerical values converts units. Use the opposite direction as a check. Compose the conversions. Other paths, if measured, must agree. No particular phase origin at another observer is needed.
3. At 21 and 38 use payments 49, 50 and 51 in the contracting direction to solve for [the positive slope](TAIL_METER.md#determining-the-slope). Use the other direction as a check, reserving its last registration. Transfer the inverse-time unit to A. This step needs stable proper clocks and a fixed local delay within each late series. **For the echo prediction** those delays may differ from the early ones. Inferring the optical length of 21 to 38 in the same note requires the stronger stability across windows. Keep the free echoes out of either inference.

The [reader](radar.py) checks the early pairs against the [nominal forecast][chart] and the eight signed books on all 992 settings. The first two nominal send dates are $(0,4)$ and $(10,18)$ for $19\to8$ and back, $(2,14)$ and $(12,28)$ for $8\to21$ and back, and $(4,20)$ and $(10,26)$ for $21\to38$ and back. The [late comparison](COLLAPSE.md) checks the remaining identities. The fit’s dates are used only to locate early and late contacts for the apparatus. A measurement has to establish independently that the chosen flights lie on the intended sides of the pulse.

## Why a finite echo carries the past pulse

Use the auxiliary chart $u=t-Z,\ v=t+Z$ in units with light speed one. Assume the line element
$$
 ds^2=F(u)^{-2}(-du\,dv+dx^2+dy^2)
$$
with $F=1$ in the early interval, a positive continuously differentiable profile with piecewise continuous second derivative, and constant $F'=b>0$ on the late interval. The $b$ in this normalization is the slope inferred above. The plane must include the complete null paths and the two worldlines throughout the experiment. Transverse and longitudinal coordinates here are effective assignments to check with the observers.

Along A and B the momenta conjugate to $v,x,y$ are conserved. The early rest condition therefore gives, on each probe’s proper time s,

$$
 \dot u=F^2,\qquad \dot x=\dot y=0,\qquad \dot v=1
$$

where the last equality follows from the timelike norm. Equal initial longitudinal position gives the same function $v(u)$ on both paths. In the tail, put $W=-1/(bF)<0$. Then $dW/ds=1$, $v=W+\mathrm{const}$ and $u=\mathrm{const}-1/(b^2 W)$. These are identities for computing local readings. A never has to read B’s time.

The light path is a straight null line of the conformal chart, so each leg between the probes obeys $(u_2-u_1)(v_2-v_1)=L^2$. Hence

$$
 (W_2-W_1)^2=(bL)^2 W_1 W_2 .
$$

The future root $r=W_2/W_1$ lies in $(0,1)$ and satisfies $1-r=bL\sqrt r$. A return after proper delay $d$ at B therefore gives $W_{\rm receive}=r^2 W_{\rm send}+rd$. Subtract two such readings. Both the delay and A’s additive origin drop out. This proves $R=r^2$ and the first equality.

**Finite window.** Require both returns before the end of the fitted interval. For $W_{\min}\le W\le W_{\max}<0$, there is room for two distinct tagged sends exactly when $R W_{\min}+rd<W_{\max}$, assuming negligible pulse widths and that the paths stay in the patch. At zero delay this requires $F_{\max}/F_{\min}>1/R$. If each return must precede the next send, use $F_{\max}/F_{\min}>1/R^2$ at zero delay. The linear tail can extend indefinitely in u yet contain only $1/(bF_{\min})$ of remaining free proper time. In a wholly flat blank with $F=1$ the calculation is simpler. Each echo takes $2L+d$, so $R=1$.

## The independent source prediction

In this plane the Ricci scalar is zero and $R_{uu}=2F''/F$ is the only nonzero Ricci component, as in [the local calculation][fit]. The supported observer has $du/d\tau_{19}=F$. Thus the Einstein contraction at 19 obeys

$$
 G(U,U)=2FF'',\qquad
 \int G(U,U)\,d\tau_{19}=2\int F''\,du=2b .
$$

The first and last slopes determine the integral independently of the intervening profile. On the Einstein branch with zero vacuum term and only the calibrated null excess, $G(U,U)=\kappa T(U,U)$ gives the second equality. A nonnegative source requires $F''\ge0$. In a matched quantum description use the stress inferred from the measured local moments, including reference subtraction and response errors. For a normally incident null beam, an independently calibrated absorbing detector gives the same density from pressure in these units. A count of payments or an available job does not identify it.

**A finite alternative to assuming the field equation.** Apply the [small-ball residual bound][balance] on the supported velocity at finitely many sample events. Use the same measured source and matched physical regions, common $\eta>0$, zero vacuum term and $\kappa=2\pi/\eta$. On a sample with $c=4\pi\ell^4/15>0$, use s for the matter entropy variation and a for the area variation. Certify the three bounds

$$
 |s-2\pi cT|\le e_b,\qquad |a+cG|\le e_a,\qquad
 |s+\eta a|\le e_s .
$$

They give $|G-\kappa T|\le \delta=(e_b+\eta e_a+e_s)/(\eta c)$. The geometric area response and physical stress must be calibrated independently of the desired return. Include finite-size and reference errors. For proper-time weights $w_j>0$ bounding the full pulse, bound the error on the integral of G from this quadrature by $e_Q$. For example, use midpoint weights equal to bin durations, split at known jumps and give a proper-time Lipschitz bound $H_j$ inside each bin. Then $e_Q\le\sum H_j w_j^2/4$. With source errors $|T_j^{\rm read}-T_j|\le e_j$,

$$
 \left|2b-\kappa\sum_j w_j T_j^{\rm read}\right|
 \le e_Q+\sum_j w_j(\delta_j+\kappa e_j).
$$

Propagate this interval, the calibration errors and the independent L interval through the decreasing return formula. This can establish a prediction below direct curvature resolution. A pulse hidden between samples invalidates an unsupported quadrature guarantee. The finite implication does not remove the need for the profile domain, the free-motion and propagation tests or the measured premises of the balances.

## Comparisons that could fail

* **Free or supported?** Send three equally spaced probes in A’s proper time. The free prediction has equal return intervals. For two laboratories held at fixed transverse coordinates with immediate reflection, the return advances u by $2L$. Since $d\tau=du/F$, the received time has derivative $F/(F+2bL)$ with respect to the send time. This is strictly increasing. The later return interval must be longer. Independent launch and clock checks matter.
* **Turnaround.** An unrecorded change $\Delta d$ between reflections adds $r\Delta d$ to the receive interval. Retain B’s turnaround record and compare an immediate reflector. An inertial approach in a flat patch can imitate a single constant ratio. Establish early rest, exclude other impulses and repeat at a second transverse separation with the same profile. At fixed b, doubling L doubles $R^{-1/4}-R^{1/4}$.
* **Strength.** Compare a blank and two independently timed nonzero exposures, keeping the plane, detector and coupling calibration fixed. If only a common gain is unknown, ratios of $(R^{-1/4}-R^{1/4})/L$ must match ratios of energy integrals. This tests transfer of a response and leaves its absolute strength open. A profile that changes across the laboratories can instead split the two determinations of b.

Run `python3 -IBS radar.py` here. The 992 preparations check the six pairs of early link identities. The 128 exact echo controls include nonzero fixed waits. The [algebra checks](radar.py) include supported and variable-delay controls, exact integrated profiles and the scalar residual identity. These calculations are supplied apparatus tests. The first independent readings still needed are stable proper intervals on the identified payments and an independently calibrated supported source on the same exposure. Keep the free return reserved.

[fit]: ../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/FIT.md#the-spacetime-description-with-gravity
[chart]: ../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/fit.py
[balance]: ../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L129-L149
