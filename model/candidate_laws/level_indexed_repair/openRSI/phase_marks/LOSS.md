# Can 10 read the cost of eight flips from an end flag?

**2a and 2b · OW-26/27 calibration · bounded opening 1486, 104 contrast funded at 10.** Suppose a second copy of a payment can latch a loss flag during the service. Read the flag just once, at the end. Can observer 40 use the frequency of losses at 10 to predict an inward acceleration at 19?

There are two tests. Frequent losses on copies of the **actual input** give a lower bound on the action of the source on the undisturbed input. Rare losses across a **complete basis of inputs** give an upper bound on the integrated spectral width. Only the second route needs a [limit on what a remote drive can do to the bit](COVERAGE.md). Neither requires a random stopping date inside a service.

**The flag is proposed apparatus.** The books establish the payment pairs. They supply no loss channel, coupling calibration, physical times, optical measurements or source identification. In particular a lost payment would be a different observation.

## Match the two endpoints

Require the funded opening at 10 on the same preparation, with all 103 additional units supplied after first clearance and before the first service of this segment. Keep that funding record when inferring parity from the contacts. [Delayed grants](LAST_UNIT.md) would change the balance accounting. Use the [eight parity changes at 10](RESETS.md#from-signed-records-to-the-one-bit-test) bracketed by receipts 1, 4, 7, 10, 13, 16, 19 and 22 at 40. At 10 start after entry $k-3$ and finish after k, counting both issues and receipts in this segment. The eight values of k are 21, 48, 75, 98, 117, 125, 148 and 175. Each pair consists of two complete services with no intervening receipt. Their interiors are disjoint. Both priorities give the same changes toward odd, $+1,-1,+1,-1,+1,+1,-1,+1$. Use the same fixed parity detector in each pair. Its **target** is the second answer in that pair.

On independent copies repeat the undisturbed preparation and control of the selected pair. Keep the same physical opening and closing events for the meter even if the added channel changes the subsequent postings. One possibility would be to replay independently established external triggers. Waiting for a service that the intervention might prevent biases the test. Count every trial, including those with a flag. For pooling below choose the eight pairs with equal probability within one preparation. Their durations may differ. Do not pool different preparations to price a single history.

## What the flag has to measure

During a pair let $i\hbar\dot U=HU$ describe the undisturbed evolution, including all controls. Identify a positive excitation A of the part covered by the gravitational source, with an independently justified energy reference. In the monitored arm require the unnormalized map K conditional on no loss to obey

$$
 \dot K=(-iH-\gamma C/2)K/\hbar,\qquad K(0)=U(0)=I,
 \qquad C\ge0,\quad \gamma>0.
$$

Here $\gamma$ is a calibrated dimensionless strength. For example a channel to a flagged sector with jump operators satisfying $\sum L_j^\dagger L_j=\gamma C/\hbar$ and no return gives this rule. Take integrable bounded-operator generators on each interval. No commutation in time is required. The direct test uses $C\le A$. The width test can use $C\ge A$. A meter proportional to the exact excitation with its scale absorbed in $\gamma$ gives both. The order of these comparisons matters.

Check dark trials, a known excitation exposure and a second strength. For an input remaining in the c eigenspace of C over duration t the survival prediction is $\exp(-\gamma ct/\hbar)$. For a variable drive the survival generally differs from the exponential of the undisturbed mean action. Check for coherent shifts, extra unflagged channels and input-dependent changes of drive. These controls alone cannot prove operator coverage on inaccessible levels. All thresholds below concern probabilities after accounting for statistical and systematic errors.

## A lower bound from the actual input

Start the arms in the same unit vector, purifying a mixed input with an idle reference. Write $\psi=U\psi_0$, $\chi=K\psi_0$. At the end let s be the probability of no flag, r the **joint** probability of no flag and the target answer, and p the undisturbed target probability. Put $S=\int\langle\psi,A\psi\rangle dt$. The same H on both arms gives

$$
 \frac{d}{dt}\langle\psi,\chi\rangle
 =-\frac{\gamma}{2\hbar}\langle\psi,C\chi\rangle,\qquad
 1-s=\frac{\gamma}{\hbar}\int\langle\chi,C\chi\rangle dt.
$$

Cauchy–Schwarz in the two detector sectors bounds the final absolute overlap by $b=\sqrt{pr}+\sqrt{(1-p)(s-r)}\le\sqrt s$. Cauchy–Schwarz in the integral and $C\le A$ therefore give, for $s<1$,

$$
 \boxed{\displaystyle
 \frac S\hbar\ge\frac4\gamma\frac{(1-b)^2}{1-s}
 \ \ge\ \frac4\gamma\frac{1-\sqrt s}{1+\sqrt s}.}
$$

At $s=1$ the two evolutions coincide on this input and the test gives zero. The last bound only needs the flag. When the undisturbed answer is certain use $b=\sqrt r$. With $p\ge1-\epsilon$ a conservative upper bound is $\min(\sqrt s,\sqrt r+\sqrt\epsilon)$. The remote part $H-A$ may change parity arbitrarily. The comparison prices A directly, even if some of A acts on a spectator. It does not identify which term caused the flip.

The formula also holds for **averages** of $S,p,r,s$ over the eight pairs. Average the overlap identity before applying Cauchy–Schwarz over intervals and time together. For the two detector sectors use Cauchy–Schwarz over intervals as well. Thus one end reading on a uniformly selected pair per repeat suffices. A remote flip with $A=C=0$ gives $s=1$ and cannot pass a positive price threshold. An unrelated dark loss with $C\nleq A$ could fake a positive price.

## Sharpness at finite strength

For the isolated detector test with arbitrary remainder $H-A$, the first bound is sharp as an infimum for every $0<s<1$, $0\le r\le s$ and $0\le p\le1$. First take $p=1$. In this case $r=s$ proves sharpness of the flag alone. Work in the interaction picture of a prescribed U taking the first basis vector e to the target of a two-level flip. The second basis vector f goes to the opposite answer. Set $C=A$ and $D=\gamma U^\dagger A U/(2\hbar)$. Then $x=U^\dagger\chi$ obeys $\dot x=-Dx$ and $S/\hbar=(2/\gamma)\int\langle e,De\rangle dt$. We want to go from e to $ze+\sqrt{s-r}\,f$, where $z=\sqrt r$.

Set $c=(1-s)/(2(1-z))$ and $R=1-c$. Both are positive. The desired endpoint is on the circle

$$
 x=c e+R(\cos u\,e+\sin u\,f),\qquad
 0\le u\le u_f,\qquad \cos u_f=(z-c)/R,\qquad u_f\le\pi .
$$

Use u as the running parameter, absorbing its speed into D. On the open arc take $v=\sin u\,e-\cos u\,f$ and $D=R|v\rangle\langle v|/(c\sin u)$. Then $\langle v,x\rangle=c\sin u$, $x'=-Rv$ and

$$
 \int_0^{u_f}\langle e,De\rangle du
 =\frac R c(1-\cos u_f)=\frac{2(1-z)^2}{1-s}.
$$

The displayed operator diverges at zero and also at $u_f=\pi$ when $r=s$. Replace the first angle $\delta$ and, if needed, the last angle $\delta$ by bounded paths joining the same ends. On each replacement interpolate the **radius about the origin** and the polar angle of x linearly over one unit of parameter. The radius decreases by order $\delta^2$ since $\|x\|^2=1-2cR(1-\cos u)$ on the circle. The radius stays bounded below for fixed $s>0$ at these ends. The polar angles are $O(\delta)$. Consequently $-\langle x',x\rangle$ is positive of order $\delta^2$ and $\langle e,x'\rangle=O(\delta^2)$. The real rank-one choice

$$
 D=|x'\rangle\langle x'|/(-\langle x',x\rangle)
$$

gives exactly $x'=-Dx$ at cost $O(\delta^2)$ on each replacement. Each resulting drive is bounded. Let $\delta$ tend to zero. The survival and target probabilities remain exact. Transform back using $A=(2\hbar/\gamma)UDU^\dagger$ and the generator of U.

For general p prescribe final undisturbed amplitudes $(\sqrt p,\sqrt{1-p})$ in the target and opposite sectors, and final no-loss amplitudes $(\sqrt r,\sqrt{s-r})$. Their inner product is b. Choose U to take e to the first vector and f along the orthogonal component of the second, or any orthogonal ray if that component vanishes. The circle proof now uses $z=b$ and endpoint $ze+\sqrt{s-z^2}\,f$. This construction can be programmed in advance. It gives no claim of joint saturation with a bandwidth limit, a specific remote drive or the source geometry.

## An upper bound from a complete basis

Now independently establish a closed d-dimensional space including every level used during the interval. Repeat the same operator schedule for a uniformly selected orthonormal basis input. The no-flag probability is $s_{\rm bas}=\operatorname{tr}(K^\dagger K)/d$. Assume $\|A\|\le\operatorname{tr} C$ throughout, sufficient for the following bound. Write $W=\int\|A\|dt$, which bounds integrated spectral width since $A\ge0$. Differentiating the determinant gives

$$
 e^{-\gamma W/\hbar}
 \ge e^{-\gamma\int\operatorname{tr} C\,dt/\hbar}
 =\det(K^\dagger K)\ge 1-d(1-s_{\rm bas}).
$$

Indeed the Hermitian generator contributes only phase to $\det K$. All eigenvalues of $K^\dagger K$ lie in $[0,1]$ since every norm contracts. The product of these eigenvalues is at least one minus the sum of their deficits. With a positive right side this gives

$$
 W/\hbar\le -\gamma^{-1}\log[1-d(1-s_{\rm bas})].
$$

The bound is sharp for a fixed rank-one $C=A$ commuting with H. For $d\ge2$ and $0<s_{\rm bas}\le1-1/d$, keep one eigenvalue of $K^\dagger K$ at a small positive t and the others at $(d s_{\rm bas}-t)/(d-1)$. Take $H=0$ and $C=A$ diagonal with each exposure equal to $-\hbar/\gamma$ times the logarithm of the corresponding eigenvalue. As t tends to zero W diverges with survival fixed.

An alternative using d independent copies with identical K prepares their normalized totally antisymmetric input. The probability that all d survive is exactly the determinant, by the action on the top exterior power.

Use the width bound **for each pair** or directly bound the product of the eight determinants. The same numerical threshold on average basis survival can hide one interval of arbitrarily large width. A basis missing a level cannot see arbitrary exposure confined to that level. Even complete undisturbed process tomography at the endpoints misses a $2\pi n$ phase on an unoccupied level inserted before a flip. That loop has identity propagator and arbitrarily large W. Conversely the [many-switch control](RESETS.md#sharp-action-for-a-bounded-number-of-switches) permits a perfect flip with arbitrarily small mean action in the absence of further tests.

### Turning width into an action floor

Let P be the parity projector and $Q=I-P$. Sum S and W over the N disjoint pairs for this paragraph. Independently bound $J=\int\|P(H-A)Q\|dt$ over them. For undisturbed parity probability y, the commutator with A contributes at most $2\sqrt{y(1-y)}\,\mathrm{sd}(A)$ to $\hbar|\dot y|$ by centring both operators. The remainder contributes at most $2\sqrt{y(1-y)}\|P(H-A)Q\|$. Use $\mathrm{sd}(A)^2\le\langle A\rangle(\|A\|-\langle A\rangle)$ and integrate the absolute rate of $\arcsin\sqrt y$, clipping y away from zero and one before taking limits. Cauchy–Schwarz over all pairs gives, for error at most $\epsilon<1/2$ at either endpoint,

$$
 N\hbar(\pi/2-2\arcsin\sqrt\epsilon)\le\sqrt{S(W-S)}+J .
$$

For $W\le N\hbar w$, $J\le N\hbar\eta$ and $a=\pi/2-2\arcsin\sqrt\epsilon-\eta>0$, a value $w<2a$ rejects the assumptions. Otherwise $S/(N\hbar)\ge(w-\sqrt{w^2-4a^2})/2$. A parity-changing remote drive with $A=0$ illustrates the need to control J on this route.

For certain flips and $J=0$ the width-to-action inequality itself is sharp. In a moving real basis $u=(\cos\theta,\sin\theta)$, $v=(-\sin\theta,\cos\theta)$ take $H=A=h|b\rangle\langle b|$ with $b=\sqrt q\,u+i\sqrt{1-q}\,v$, $0<q\le1/2$, $h>0$. The solution follows u up to phase at $\hbar\dot\theta=h\sqrt{q(1-q)}$ and energy $hq$. Stopping at $\pi/2$ gives $S=q W$ and $\sqrt{S(W-S)}=\pi\hbar/2$ per flip. The separate determinant inequality need not also be saturated.

## What the clock at 40 would predict

Use [the source and transfer premises](FALL.md#the-physical-premises), replacing the autonomous clock assumption by one of the two tests above. Measure T at 40 between receipts 1 and 22. Use light speed one, $\ell^2=G\hbar$ and independently calibrated G and $\hbar$. Require the action at 10 in the same redshift convention as 40, with total unperturbed covered action $S\le Z\tau/G$ for combined pair duration $\tau$ and mass length divided by 40's lapse Z. This comparison concerns the undisturbed source alone. The flag apparatus on the other copies need not be inside it.

Keep the regular static spherical interior with nonnegative density, $\rho+p_r\ge0$, Einstein balance, the same exterior vacuum band, causal crossings and negligible probe disturbance. For a weak outward light pilot from 19 to 40 require the reception to emission spacing ratio at least one and the arrival to launch sine ratio at most one half. For tangential launch a radial crossing D in 40's units has $D/Z>C_0=2.411$. For launch sine at least 0.9999 take $C_0=2.13$. The [release inequality](FALL.md#predict-the-release-without-using-it-in-the-fit) gives $gD^2/Z\ge2/3$ for the initial inward acceleration measured by local short radar at 19 on a probe released from rest there.

If $L\le S/(8\hbar)$, fourteen crossings outside the pairs give $T\ge14D+8L\ell^2/Z$. Arithmetic and geometric means give $T^2>448C_0 L\ell^2$ for $L>0$. Maximizing $D^2(T-14D)$ at $D=T/21$ gives $gT^3\ge7056L\ell^2$.

| Proposed test at $\gamma=1/4$ | Pilot | L at least | $T/\ell$ greater than | $gT^3/\ell^2$ at least |
|---|---|---:|---:|---:|
| Actual inputs, mean $s\le(15/17)^2$ | Tangent | 1 | 32.8 | 7,056 |
| Actual inputs, mean $s\ge7/8$, mean $r\le49/64$, certain target | Tangent | 2 | 46.4 | 14,112 |
| Same two thresholds, target error at most $10^{-4}$ | Near tangent | 1.6928 | 40.1 | 11,944 |
| Complete basis, $d=2$, $s_{\rm bas}\ge0.70$ in each pair, certain flips and $J=0$ | Tangent | 0.8879 | 30.9 | 6,265 |

The last row uses $w\le4\log(5/2)<11/3$. A constant drive $H=A=C=\hbar\omega(I+Y)$ with the Pauli Y matrix for duration $\pi/(2\omega)$ flips a computational bit. Both its actual and basis survivals equal $(1+e^{-\pi/4})/2$, passing the first and last rows. Keep the release out of the fit and use an upper error bar on T to infer an acceleration floor. The prediction is for the whole source on this preparation.

Run **python3 -IBS loss.py** here. The [replay](loss.py) checks both priorities, the sharp paths on rational examples, the loss and determinant thresholds, and the conditional pilot and release numbers. It supplies no physical flag readings.
