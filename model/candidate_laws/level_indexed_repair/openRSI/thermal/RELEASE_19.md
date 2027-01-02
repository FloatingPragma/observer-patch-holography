# Can 19 use two of its own receipts to predict a local release?

**2a and 2b · OW-26/27 calibration · bounded Level 202, opening 1486.** In both [one-unit trials](ONE_UNIT.md), observer 19's receipts **8 and 10** bracket a change in the answer to a single question at 8. The change is complete before any delayed unit arrives. The two trials have opposite final answers. Each alone supports a conditional lower bound on the mean signed acceleration of a released probe at 19.

The comparison needs neither a matched pair of grant channels, another station at a specified radius, an optical pilot nor a static vacuum exterior. It needs an operational reading of the memory, a calibrated local duration, energy coverage, spatial measurements and a pressure bound. A separate drive test allows a varying generator. The radial Einstein balances are hypotheses of this test.

[Archived records](../phase_marks/delay_trials.json.gz) · [Acquisition](../phase_marks/acquire_delay.py) · [Exact checks](release_19.py) · [Static source comparison](../../experiments/tidal_shape/registration/sky/MASS.md)

## A question settled before clearance

Use reversed priority, zero shift, route and command, thresholds 113 and 118. Count signed entries and receipts from one after first clearance. Give 66 units at 10 and then either 36 or 37 there at the cut after 10[114]. Use the books through **the first clearance after this choice**. In the trial with 36 leave the remaining unit on reserve. No later admission enters this comparison.

At 8 ask which came first, the **19th receipt from 3** or the **ninth issue to 3**, answering “neither yet” if neither has occurred. Read the existing entries. This rule makes a first answer permanent once decided.

| At 8 | 36 admitted | 37 admitted |
|---|---|---|
| Receipt 23, entry 45 | 16 from 3 and 7 to 3 | Same |
| Entries 54 and 55 | Issue, receipt | Receipt, issue |
| Receipt 28 | Entry 55, issue first | Entry 54, receipt first |
| Entry 56 | Issue to 19 | Issue to 19 |

The separate receipt and issue lists at 8 agree. The interleaving supplies the distinction. Each sampling mark at 8 ends an intake and is followed by an issue. Neither needs a cut through a group of incoming payments.

Match directed payments by occurrence. Consecutive portions of one book are abbreviated below. The arrows between books are matched transfers.

* After the choice, 10[115] → 3[71], then 3[76] → 8[36], then 8[38] → 19[13]. Thus the admission is already past when 19 reaches receipt 8 at entry 15.
* 19[15] precedes 19[16] → 8[45]. The answer at 8 must still be undecided on any order-respecting cut through 19[15].
* The two decisive entries precede 8[56] → 19[19], receipt 10. The answer must be settled on a cut through that receipt. Even the 36-unit arm has 19[20] before the later admission.

These are statements about compatible cuts, without synchronized clocks. Observer 19 can receive the answer from 8 in a subsequent comparison. The payment at 19[19] need not include a copy of 8's book. No reversal, erasure or repeated interrogation of a single original is used.

## What action is required?

Let T be elapsed time **on 19** between the two receipts. Test one effective quantum description using this clock on the comparison interval. On each endpoint cut a fixed instrument on a copy of the covered apparatus must return the prescribed memory answer. Require a consistent identification of the instrument and units across the interval. A clock or external computer setting the display separately at each endpoint fails this test. The order proof fixes the answers of a faithful reading, independently of the dates of the intervening entries at 8. Physical access to this same question and a duration T are additional premises.

For the two outcome distributions of the instrument at the initial and final cuts use an upper bound $b\le1$ on $\sum_y\sqrt{p_y(0)p_y(T)}$. For certain answers $b=0$ in **each** trial. Even the binary question “has either occurred” suffices. Errors at most e on each binary answer permit $b\le\min(1,2\sqrt e)$. Use simultaneous bounds from the instrument or the theorem giving the probabilities. The two archival examples are not a frequency sample.

Suppose the apparatus has a finite unitary description on this interval. Include all memory, timing, controls and relevant surroundings, or justify a dilation with the same energy accounting. Use one laboratory identification over time. Write H for the generator in 19's units with instantaneous ground shifted to zero. Let
$$
 E(t)=\operatorname{Tr}\rho_t H(t),\qquad A=\frac1\hbar\int_0^T E(t)\,dt .
$$
An arbitrary change of moving basis can alter this excitation. Fix the physical transport of the apparatus and the work convention independently of the release. We seek $A\ge\alpha$.

**Autonomous case.** With constant H and certain distinct answers one has $\alpha=\pi/2$. To see this, purify the preparation and evolve only the apparatus. Its overlap with the initial vector is zero by inserting the measurement effects and applying Cauchy–Schwarz. Average $\cos x\ge 1-2(x+\sin x)/\pi$ on the energy phases $x=ET/\hbar\ge0$. Both trigonometric averages vanish. This is the usual [Margolus–Levitin bound](https://arxiv.org/abs/quant-ph/9710043). With overlap at most b in modulus the same proof gives $\alpha=\max(0,\pi/2-b\sqrt{1+\pi^2/4})$. A time-independent scalar offset does not affect the comparison.

### A driven apparatus

For a prescribed piecewise smooth H, compare the actual mean with the reading of the **same instantaneous energy instrument on copies of the initial preparation**. Write $E_0(t)=\operatorname{Tr}\rho_0 H(t)$ and $A_0=\int E_0\,dt/\hbar$. The subscript denotes the prepared copy, not a second time coordinate. A bound $A_0-A\le w$, with $w\ge0$, gives
$$
 \boxed{A\ \ge\ \alpha=\frac{\sqrt{w^2+4(1-b)^2}-w}{2}.}
$$
It is enough to compare changes of energy. Neither a temperature nor a bound on the number of levels is needed.

**Proof.** Write $\psi_t$ for the purification and $z(t)=\langle\psi_0,\psi_t\rangle$. Positivity gives
$$
 \hbar|\dot z|=|\langle\psi_0,H(t)\psi_t\rangle|
 \le\sqrt{E_0(t)E(t)} .
$$
Integration and Cauchy–Schwarz give $1-b\le |1-z(T)|\le\sqrt{A_0A}$. Solve the resulting quadratic. The preparation need not commute with H.

**Measure the comparison.** On a schedule of constant settings with jumps $\Delta H_j$ at times $t_j$, the exact finite test is
$$
 A_0-A=\sum_j\frac{T-t_j}{\hbar}
 \operatorname{Tr}[(\rho_0-\rho_{t_j})\Delta H_j].
$$
Compare the energy change for the same switch on a freshly prepared copy and on a copy run to the switch. Account for the actual incoming memory. The formula uses continuous evolution of the preparation through an instantaneous change of generator. An extra kick to the preparation must be included in the dynamics. Between switches both energy readings are constant. Their difference starts at zero, which proves the sum.

For smooth segments integrate $(T-t)\operatorname{Tr}[(\rho_0-\rho_t)\dot H(t)]/\hbar$ and add the jump terms. The evolution term in the derivative of $E(t)$ vanishes by the commutator. Scalar energy offsets cancel. For a continuous drive one can sample times with density $2(T-t)/T^2$ and multiply the mean power difference by $T^2/(2\hbar)$. Use the same calibrated settings, including phase references, for both readings. Include estimation errors in w. Neither the grant count nor the net work on the evolving apparatus alone is this reading.

**Control with zero actual power.** Work in units $\hbar=1$. Put $\omega=\pi/(2T)$, $u(t)=(\cos\omega t,\sin\omega t)$ and $v(t)=\dot u/\omega$. In this rotating basis specify the physical H by the matrix
$$
 \begin{pmatrix} e&-i\omega\\ i\omega&\omega^2/e \end{pmatrix}\qquad(e>0).
$$
In the fixed laboratory basis it rotates with u and v. It is positive of rank one. Starting from $u(0)$ the exact evolution is $e^{-iet}u(t)$, which flips a fixed binary detector. The actual mean is e at all times and its power is zero. Yet $A=eT$ can approach zero. Here $A_0=T(e+\omega^2/e)/2$ diverges. The matched comparison detects this alternative.

### Sharpness for the driven energy test

For fixed $0\le b<1$ put $q=1-b$. Keep $\hbar=1$. Let $\theta$ increase smoothly from zero to $L=\arccos b$, set $s=\sin\theta$, and choose $d,c>0$. Use the two-component vector
$$
 \psi=e^{-i\chi}(\cos\theta,e^{-i\phi}s),\quad
 \phi'=\frac c{s+d},\qquad \chi'=c\left(s+d-\frac{s^2}{s+d}\right),
$$
where primes denote derivatives in $\theta$ and both phases start at zero. For $v=i\partial_\theta\psi$ set $H=\dot\theta vv^*/[c(s+d)]$. Since $\langle v,\psi\rangle=c(s+d)$, this gives the stated evolution. Testing the initial ray gives outcome overlap exactly b. Directly
$$
 A=c(q+dL),\qquad \frac{q-dL}{c}\le A_0\le\frac q c+4cdL .
$$
Indeed $|v_1|^2=s^2+(\chi')^2\cos^2\theta$ for the first component, $0<\chi'\le2cd$ and $s-d\le s^2/(s+d)\le s$. For any $c>\alpha/q$, $q(1/c-c)<w$. Take d small enough to respect the work cap, then let c decrease to $\alpha/q$ and d tend to zero. This proves the infimum for the action test with unrestricted generator norms. It asserts no saturation of a gravitational bound or realization of this control by the repair law.

## From the same interval to acceleration at 19

Take light speed one. Keep 19 at fixed areal radius R in a proposed spherical description. Use 19's proper time t from receipt 8 to 10 and an orthogonal radial coordinate r defined by sphere area. The tested metric on this domain has the form
$$
 ds^2=-N(t,r)^2dt^2+dr^2/F(t,r)^2+r^2d\Omega_2^2,\quad
 N(t,R)=1,\quad F^2=1-2m(t,r)/r-\lambda r^2,\quad\lambda=\Lambda/3 .
$$
Require a regular centre, positive N and F through 19, and a correspondence of these slices with the two memory cuts and the intervening evolution. Use this reconstruction only where tested. The observer's measured clock sets the scale. No microscopic update order is used for t.

**Measurements before the release.** Establish the intrinsic Gaussian curvature $\Omega=1/R^2$ of 19's round sphere and $h(t)=\partial_l\log r=F(t,R)/R>0$, where $dl=dr/F$ on a slice. For example compare the areas of two neighboring spheres and the proper radial gap on that slice. In the small-gap limit half the change of log area per unit gap gives h. Require independently surveyed angles, radial distances and matching events, with finite resolution or extrapolation errors bounded. A level label supplies none of these measurements. Establish a lower bound $p_*(t)$ on radial pressure at 19 separately. In particular $p_*=0$ works for nonnegative pressure there. Allow tension with the appropriate bound.

**Independent source premise.** Use the density $\rho$ and radial pressure $p_r$ measured by the observers normal to the slices, including supports and supplies. This $\rho$ denotes energy density. Require $\rho\ge0$ and $\rho+p_r\ge0$ through the ball. Set
$$
 U(t)=\int_0^R N(t,r)\rho(t,r)\frac{4\pi r^2}{F(t,r)}\,dr .
$$
The comparison requires a certified $\eta>0$ with
$$
 \int_0^T U(t)\,dt\ \ge\ \eta \int_0^T E(t)\,dt .
$$
An integrated bound suffices. Show which part of the effective quantum generator is covered by this very source in 19's units. A timing circuit outside the weighed region, an uncounted energy flux or a fitted gravitational mass using the very releases under test could invalidate the inference. No conservation of the enclosed mass is assumed.

**Prediction.** Release a negligible probe at rest relative to 19. Define g to be the initial inward acceleration in local proper distance, positive toward the centre. Average initial accelerations from separate matched releases over 19's interval with uniform weight in t. This is not the trajectory average of a single falling probe. With G determined independently, the prediction on each trial is
$$
 \boxed{\displaystyle
 \langle g\rangle\ \ge\
 \frac{3\Omega\eta G\hbar\,\alpha}{T}
 +\left\langle\frac{4\pi G p_*-\Omega+h^2}{h}\right\rangle .}
$$
In a static fit a single release tests the constant left side. With varying readings the pressure and ruler terms must use the same averaging measure. Use a lower confidence bound on the complete right side, respecting correlated uncertainties and requiring h bounded away from zero. An undetectably small predicted excess is still a consequence on the domain of the premises. The sign of the total acceleration need not be positive.

**Radial implication.** Assume the two spherical Einstein balances in this chart. In the notation of [Andréasson, Kunze and Rein, equations (1.7) and (1.8)](https://arxiv.org/pdf/0706.3787#page=7) take $N=e^\mu$ and $F=e^{-\lambda_{\rm metric}}$, restore G and put the constant cosmological term on the geometric side. Explicitly the mixed time and radial components of the Einstein tensor are $(F^2-1)/r^2+2F\partial_r F/r$ and $(F^2-1)/r^2+2F^2\partial_r\log N/r$. Thus, slice by slice,
$$
 \partial_r m=4\pi G r^2\rho,\qquad
 F^2\partial_r\log N=m/r^2+4\pi G r p_r-\lambda r .
$$
The constraints have no time derivatives. A nonzero flux is allowed by these equations. A full fit must satisfy the remaining field equations as well. Subtraction gives
$$
 \partial_r\log(N/F)=4\pi G r(\rho+p_r)/F^2\ge0 .
$$
Consequently $N/F\le1/F(t,R)$ throughout the ball. Integrating the first balance gives $m(t,R)/F(t,R)\ge G U(t)$.

A worldline at fixed R has signed outward proper acceleration $F\partial_r\log N$, since $\Gamma^r_{tt}=F^2N\partial_rN$. At release the free probe has that same acceleration inward relative to the supported observer. Instantaneous rest eliminates all terms involving radial velocity. In particular, using $m=m(t,R)$ here,
$$
 gh=m/R^3+4\pi Gp_r-\lambda,\qquad
 \Omega-h^2=2m/R^3+\lambda .
$$
Adding cancels the unknown cosmological term. Dividing by h, averaging and applying the source premise proves the prediction. No use of the acceleration was made in fitting T, the detector, the work comparison or the coverage.

**Controls.** A constant-curvature vacuum with no mass has $g=-(\Omega-h^2)/h$, saturating the ruler term alone. It cannot meet the positive excess for nonzero covered action with $p_*=0$. Conversely one can take $m/R^3=\lambda>0$ and $p_r=0$ at 19. Then $g=0$ despite positive mass, and the full combination still reports $3\Omega m/F$. This rules out testing the source by the sign of g alone.

The signed records establish the bracket and the two answers. They do not establish an autonomous generator, the drive readings, absolute duration, coverage, ruler readings, pressure, the radial field equations or an independent G. This is a conditional local prediction for OW-26/27. It does not derive Newton's constant, a complete inverse-square survey or light bending.

Run `python3 -IBS release_19.py` here to verify the brackets, the opposing registration orders, algebra for the driven controls and the local mass and release identities. The smooth integral bounds are analytic.
