# What can free probes predict about light and fall?

**2a and 2b · OW-26 and OW-27 · Conditional.** Two successful crossings at **0.90 times local light speed** would already refute the proposed conversion of five recorded count ratios into stationary clock ratios, given the free flight assumptions below. Two launch speeds tested in one direction instead allow observers to infer a clock ratio and predict an arrival bearing for light. A third speed bounds the whole sweep of light and the return time. These tests need no vacuum profile, optical trace signs or specified gravitational strength.

[Five purchases](WIDE.md) · [Signed records](wide.json.gz) · [Replay and synthetic checks](pilot_bearings.py) · [Earlier crossing test](SCAN.md) · [Timing from light](ECHO_SWEEP.md)

## Start with the actual receipts

Use the [wide experiment](WIDE.md) at bounded Level 202, opening 1486, command, shift and route zero, thresholds 113 and 118. Give Y to 8 and the remainder of 1040 to 23. Compare 104 complete purchases at each setting, separately at both intake priorities. Observers 3 and 10 can each determine the ratio x by local payment balances. We check both predictions against the full receipt counts of 19 and 40.

| Y | 0 | 260 | 520 | 780 | 1040 |
|---|---:|---:|---:|---:|---:|
| 19 per purchase | 72 | 192 | 312 | 432 | 552 |
| 40 per purchase | 552 | 432 | 312 | 192 | 72 |
| $x=$ receipts at 40 divided by receipts at 19 | 23/3 | 9/4 | 1 | 4/9 | 3/23 |

**Tested hypothesis.** On a matched stationary interval the proper duration at each endpoint is a fixed local gain times the square root of its count. Thus the squared rate ratio of 40 to 19 is $z=gx$ for one unknown $g>0$. Require this comparison to transfer to the pilot flights. The counts alone give no such guarantee.

Send a free massive pilot from 19 to 40 on **Y = 0** and from 40 to 19 on **Y = 1040** at the same locally measured speed v. Require both pilots to arrive still moving. On any static description with stationary endpoints the local Lorentz factor times the stationary rate is conserved along a free trajectory. Thus the arrival Lorentz factors squared are $1/[(1-v^2)z_{\max}]$ and $z_{\min}/(1-v^2)$. Both exceed one. Consequently

$$
(23/3)^2=z_{\max}/z_{\min}<1/(1-v^2)^2,\qquad
v>\sqrt{20/23}=0.9325048\ldots .
$$

This uses only the two extreme settings. Even at 0.95, two successes would require $z_{\max}>6877/1200$ and $z_{\min}<1200/6877$. The bound is sharp for unrestricted static spherical comparisons. Choose $g=1$, a positive rate monotone between the inferred endpoint values on each setting, and finite positive radial length per radius increment. For any v above the bound the radial pilots have positive speed throughout. No deadline is imposed. Failure to see a pilot has other explanations and cannot establish the clock rule.

## Two speeds determine the rate without that rule

Consider a single stationary, spherically symmetric account of the records. Use local light speed one, a common radial frame convention and a direct outward leg. A launches at areal radius R. At radius r let $D=r/R$, $N$ be the stationary rate relative to A, $B=D/N$ and $dL=d\ell/r$ for proper radial length $d\ell$. These are relations between observer surveys. No clock origin is compared. Match events on the same receiving sphere even when two pilots hit different marks.

For pilot i use speed $v_i$, $k_i=v_i^{-2}-1$ and a nonzero launch sine $p$ from the radial direction. Record sine $P_i$ on arrival in the local stationary frame. Conservation of energy per unit mass gives local Lorentz factor $\gamma_i/N$ from launch value $\gamma_i$. The angular momentum per unit mass is $R\gamma_i v_i p$. Dividing it by the local momentum and radius gives

$$
K_i=(p/P_i)^2=B^2+k_i(B^2-D^2).
$$

For $0<k_1<k_2$, put $C=(K_2-K_1)/(k_2-k_1)$ and $X=K_1-k_1 C$. The predictions are

$$
D^2=X-C,\qquad N^2=1-C/X,\qquad P_{\rm light}=p/\sqrt X .
$$

This needs neither a measured endpoint radius ratio nor an exchanged clock signal. Keep both as checks. A third pilot must land with $K_3=X+k_3 C$. A separate clock or arrival speed can reject the inferred N. Require positive squared lengths and rates, and access to the receivers.

**If both speed settings repeat but their values are unknown.** Use 19 as sender and 40 as receiver with the count hypothesis. The endpoint identity also works inwards. The radius ratios can vary across settings. The measured $q=K_2/K_1$ must satisfy

$$
q(x)=\frac{1+k_2(1-gx)}{1+k_1(1-gx)}=\frac{a+bx}{1+cx}.
$$

Three distinct settings fix the fractional linear function by linear equations. Require it to be decreasing with positive physical factors at every tested x. For $h=b/c>a>1$ the solution is $k_1=(a-1)/(h-a)$, $k_2=hk_1$, $g=(b-c)/(1-a)$. Check the original equations and reject singular or inadmissible solutions. Use Y of 0, 520 and 1040. Withhold **both** remaining q values. For example the four readings in order 0, 260, 780, 1040 must give

$$
\frac{(q_3-q_1)(q_4-q_2)}{(q_4-q_1)(q_3-q_2)}=\frac98,
$$

by cancellation of the denominators. The [earlier release test](WIDE.md#which-release-does-the-comparison-predict) gives that number for a different observable under stronger assumptions. Here use only the directions of free pilots. This variant uses the proposed count calibration to infer the speeds. To test that calibration independently, establish the speeds locally.

**A control on the actual records.** Every incoming contact at 19 is from 8 and every one at 40 is from 23. This holds on all 1,040 purchases counting both priorities. Mapping only the last contact to a fixed incidence angle at each endpoint gives identical arrival angles for the two pilots at fixed launch angle. It cannot give the varying q required here. The records contain more information than these contacts. This rules out that simple direction reader only.

## A finite interval for the hidden light path

Launch three pilots at the same $0<p<1$ with $0<k_1<k_2<k_3$. Require outward passage to a common radius without turning. Record the unwrapped sweep $\Phi$ to each receiving mark. For timing reverse the **arrival** velocity at the mark, retrace the path and remove the turnaround in A's units. Let t be half this corrected duration on A's clock. Reserve the corresponding light measurements.

For either $f=\Phi$ or $f=v t$, use $f_i=f(k_i)$. Define

$$
J=\frac{k_2 f_1-k_1 f_2}{k_2-k_1},\qquad
E=\frac{k_1 k_2}{k_3-k_1}
\left(\frac{f_3-f_2}{k_3-k_2}-\frac{f_2-f_1}{k_2-k_1}\right).
$$

Then $E\ge0$ and

$$
J\le f(0)\le J+(1+k_3)E.
$$

If an even slower pilot reaches the ring with $k_4>k_3$, raise the lower bound to $J+(1-k_3/k_4)E$. Its time and bearing are unused. The upper and lower expressions need no absolute radius. For fixed speeds carry reading errors through the linear combinations with their signs. For uncertain speeds keep all feasible ordered triples and take the union. Compare two preparations by subtracting opposite endpoints, including errors in registration, corrected handling and launch direction. A gravitational excess requires a separate matched baseline.

**Proof.** Put $A=B^2-p^2$, $C=B^2-D^2$ along the path. The local sine is $p/\sqrt{K}$ and the local speed is $v\sqrt K/B$. Resolving the motion into radial and transverse parts gives

$$
d\Phi=\frac{p\,dL}{\sqrt{A+kC}},\qquad
v\,dt=\frac{R B^2\,dL}{\sqrt{A+kC}} .
$$

Since $A-C=D^2-p^2>0$, passage at positive k implies $A>0$ and direct light passage. Both integrals have a positive weight independent of k. Use $x^{-1/2}=\int_0^\infty dw/[\pi\sqrt w(x+w)]$ for positive x, by substituting $w=x t^2$. The second divided difference at three k values has nonnegative integrand with factor

$$
\frac{C^2}{(A+k_i C+w)(A+k_j C+w)(A+k_l C+w)}.
$$

With $k_0=0$, the factor for 012 equals that for 123 times $(A+k_3 C+w)/(A+w)$. This multiplier lies between zero and $1+k_3$. Passage at $k_4$ gives the stronger lower bound since $C\ge-A/k_4$. Integrate the inequalities. The divided differences times $k_1 k_2$ are respectively $f(0)-J$ and E. In particular exact linearity at three speeds forces $C=0$ throughout a smooth band, so the stationary rates are equal there. The bounds apply to full readings before taking contrasts.

## What the same directions imply for a free release

Write $F=dr/d\ell>0$, $u=\ln N$ and primes for $d/dL$. The initial inward acceleration a in areal radius on a released observer's own proper clock is $F^2 du/dr$ by the radial geodesic equation at rest. Thus $m=r^2 a/R=DFu'$. A positive endpoint change of u implies inward fall somewhere. A stricter test uses the sign of $\Phi_2-\Phi_1$. If it is positive, then $C<0$ somewhere by the integrals, hence u is positive there. If the final u is nonpositive, inward fall must be followed somewhere by outward fall. This excludes any single constant m even when both clocks agree at the endpoints.

For a proposed constant m one can bound its magnitude with two pilots. Put $Z=dL/dD$, $D_b$ the final D and $\beta=(k_2-k_1)/(1+k_2)$. Since $D'=DF$, $du/dD=mZ^2$. The second pilot's passage gives $K_1-p^2\ge\beta(D^2-p^2)$ by linear interpolation between $k=-1$ and $k_2$. Cauchy–Schwarz on the first sweep therefore yields

$$
|m|\le\frac{|u_b| p}{2\beta\Phi_1^2}
\ln\frac{(D_b-p)(1+p)}{(D_b+p)(1-p)} .
$$

This is a one-sided check on the inverse-square proposal. To recover m locally measure how the bearing changes across neighbouring rings. Set $\psi_i=\arcsin P_i$, $W_i=-d\psi_i/d\Phi_i$ and $Q_i=(1+k_i)B^2/K_i$. Since $d\Phi_i/dL=\tan\psi_i$, differentiation gives

$$
W_i=\tfrac12(\ln K_i)'=F-Q_i u',\qquad
u'=\frac{W_1-W_2}{Q_2-Q_1},\qquad F=W_1+Q_1u'.
$$

Here $Q_2>Q_1$ since $D^2>0$. Hence the pilots predict $m=DFu'$ separately at each ring. A uniform term would give $m=M-\lambda D^3$ in dimensionless units. Two rings determine the proposed coefficients, a third tests the form. Such a fit cannot establish an unfitted G. An independently measured inertial source, a law fixing the coefficient and error control on the derivatives are still needed. Finite differences without a remainder bound do not establish a pointwise acceleration.

## Replay and limits

Run **python3 -IBS pilot_bearings.py** here. The count and last-contact tests use [measured records](wide.json.gz). The remainder is synthetic. Exact rational controls recover two speeds and a gain, vary the radii and break one withheld comparison. For an example with $D_b=2$, $F=1$, $u=0.1(1-1/D)$, $p=0.6$ and k values $1/8,1/2,1,2$, the sweep interval is 0.3489716 to 0.3490402 radians. The half-duration in units of R lies between 1.0811487 and 1.0814307. Direct light integration gives 0.3489910 and 1.0812277. An unreported delay adding 0.01 to the middle scaled duration violates convexity. Other waits could pass.

The checks cover 30 light readings and 45 local slopes, including a rise and fall with equal endpoint rates. The numerical tests check the formulas. No free pilot or light trajectory has been identified by this calculation on opening 1486. The common geodesic description, angles, speed standards and timing controls are still physical premises.
