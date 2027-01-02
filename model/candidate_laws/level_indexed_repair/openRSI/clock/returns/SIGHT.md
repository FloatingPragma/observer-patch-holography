# From a source at 19 to a direction and a clock comparison

**2a and 2b · OW-27 · Level-indexed repair v0.1, bounded Level 202, opening 1486.** Observer 19 measures the direction from which a payment arrives from 8. How far must it move across the sky after a measured exposure? For an initially transverse link, two recorded deadlines turn a positive source estimate into a minimum angle. Five later directions dated on 8's clock predict the direction and relative time of two further arrivals on 19's clock.

The [signed books](DEADLINES.md#which-events-provide-the-deadlines) identify the transfers on all 992 settings. The angles, emission times in proper units and direct optical interpretation are proposed measurements. The apparatus tests below use supplied readings.

## A source prediction without a tail fit

Keep 19 supported at the spatial origin and test the hypothesis that 8 is free from early rest. Use the [positive plane](DEADLINES.md#a-comparison-on-one-clock) throughout with $u=t-Z$, $v=t+Z$ and $ds^2=F(u)^{-2}(-du\,dv+dx^2+dy^2)$. The spatial frame $F\partial_x,F\partial_y,F\partial_Z$ at 19 is nonrotating. Along $U=F\partial_t$ the first two covariant derivatives vanish and $\nabla_U(F\partial_Z)=F'U$, as required for Fermi–Walker transport. Light rays are straight as unparameterized paths in these conformal coordinates. Thus the direction **towards** 8 measured at 19 is parallel to 8's spatial position at emission.

Compare the payments that 8 sends back on intakes 3 and 198. Number each intake by the triple of 19 containing the triggering payment, as in the [replay](deadline.py). Write $\theta_i$ for the direction's angle to positive Z. Take nonzero transverse separation L. At emission $Z_i=L\cot\theta_i$. Along 8's geodesic $dv/du=1/F^2$ and the transverse position is constant. The first emission lies in $[u_3,u_4]$, the second in $[u_{198},u_{199}]$, by causal order. The endpoints are issues at 19. With $\tau$ the proper reading at 19 and $d\tau=du/F$,
$$
 2L(\cot\theta_3-\cot\theta_{198})=2(Z_3-Z_{198})
 \ge \int_{\tau_4}^{\tau_{198}}(F-F^{-1})\,d\tau \ge B .
$$

For B take any certified lower bound such as the [finite stress estimate](DEADLINES.md#what-an-independent-field-measurement-can-predict). On the exact positive Einstein branch one may use $B=(\kappa/2)\int_{\tau_4}^{\tau_{198}}(\tau_{198}-s)^2 T(U,U)\,ds$ with independently calibrated coupling. Check the common source, reference subtraction, response and coverage of the interval. Inferring the pulse from the direction change itself would make the test circular.

Assume the first round trip is in the early flat region. Both legs must fit in $P_3=\tau_4-\tau_3$. Thus $2L\le P_3\sin\theta_3$, even with arbitrary nonnegative waits. For $B>0$ the direction must change, with
$$
 \boxed{\frac{\sin(\theta_{198}-\theta_3)}{\sin\theta_{198}}
 =\sin\theta_3(\cot\theta_3-\cot\theta_{198})\ \ge\ B/P_3.}
$$
For independent early transverse alignment the left side is $\tan(\theta_{198}-\pi/2)$. Under the [equal-period tail assumptions](DEADLINES.md#a-bound-in-periods) the last 46 intervals alone give a geometric lower bound $B=2116bP^2$. At $bP=1/8000$ this requires a tangent of at least $529/2000$. The stress version allows unequal periods and a varying profile.

These angles require an independently identified pulse axis or a stated constraint on the alignment. Two supported stations have a constant direction in this frame. The change here comes from relative motion across the exposure. A kick or another relative motion can also change a direction. This result alone does not establish bending by a stationary gravitating body.

## The seven transfers

The [reader](sight.py) matches the last seven finite returns to **186, 188, 190, 192, 194, 196, 198** in every setting. Issue 200 has no later deadline. Use the first five directions for calibration. Reserve the directions and arrival intervals for 196 and 198. Condition on their actual send readings from 8.

Use a stable proper clock at 8. Send times $s_i$ date physical emission. At 19 measure the direction at first arrival in a transported frame. Later registration can preserve this bearing if the apparatus records it before processing. Use first arrival for timing or a common additive delay at 19. Include errors from any allowed change in delay. Identifying a paying neighbour alone supplies no optical bearing.

## Why five directions suffice

Assume the same free trajectory throughout and a linear tail $F'=b>0$ including all seven emissions and flights. Set $F=b(u-u_c)$. In 8's proper unit,
$$
 W=s-T=-1/(bF)<0,\qquad u=u_c-1/(b^2W),\qquad v=v_c+W .
$$
These identities follow from $du/ds=F^2$ and $dv/ds=1$. T is an unknown time origin on 8. Let $C=v_c-u_c$, $e_Z$ point along the pulse and $e_X$ along the transverse displacement towards 8. At emission the vector towards 8 is $L e_X+Z e_Z$ with $2Z=C+W+1/(b^2 W)$. Multiply by $2W$ to get a vector quadratic
$$
 P(s)=e_Z(W^2+CW+1/b^2)+2L W e_X,\qquad
 n(s)=-P(s)/|P(s)|.
$$
No pulse axis is supplied to this fit. Two nonparallel directions determine the plane. Require all the others to lie in it. In any orthonormal basis of this plane solve the five linear equations $\det(n_i,P(s_i))=0$ for the six coefficients of $P=p_0+p_1s+p_2s^2$.

Any two solutions have determinant of degree at most four, vanishing on five distinct send times. Thus they are parallel identically. The physical polynomial has relatively prime components, since its transverse component vanishes only at T where the longitudinal component is $1/b^2$. Its degree is two. Thus every nonzero solution is a constant multiple of it. Normalize $|p_2|=1$ and use the sign giving $P(s_i)\cdot n_i<0$ for every i. Recover
$$
 e_Z=p_2,\qquad h=p_1-(p_1\cdot e_Z)e_Z,\qquad
 L=|h|/2,\quad e_X=h/|h|,\quad T=-p_0\cdot h/|h|^2,
$$
$$
 1/b^2=P(T)\cdot e_Z,\qquad C=p_1\cdot e_Z+2T.
$$
Require $L>0$, a positive inverse square, $s_i<T$ and $-1/(bW_i)\ge1$. Check the same window, free motion, direct signals, clock stability and frame transport independently. A solution outside the actual tail or failing the timing deadlines is inadmissible.

## Both predictions for the same signal

For each reserved s use the direction $-P(s)/|P(s)|$. Put $Z=P(s)\cdot e_Z/(2W)$ and $R=\sqrt{L^2+Z^2}$. The direct signal increases u by $R+Z$ before reaching 19. Therefore the receiver sees
$$
 F_R(s)=-\frac1{bW}+b(R+Z),\qquad
 \Delta\tau_{19}(i,j)=\frac1b\log\frac{F_R(s_j)}{F_R(s_i)} .
$$
The interval follows by integrating $du/F$ on 19. Compare both arrivals to 194 in the same unit as 8, or use the ratio of the two intervals to remove unit conversion. The observed interval ratio divided by the corresponding emission interval ratio is a dimensionless clock comparison. The direction fit uses no reception dates. A delayed credit with uncontrolled drift cannot check the clock prediction.

As a further independent comparison, on the [positive Einstein branch](RADAR.md#the-independent-source-prediction) 19 measures $\kappa\int T(U,U)\,d\tau_{19}/2=b$ over the pulse. Convert units independently before comparing this with the inferred b. The calculations alone give no stress calibration. Even a successful late fit allows inertial motion seen from an accelerated receiver on a flat patch. The earlier shared history and source measurement matter.

## Four directions and an independent slope

With four directions there are at least two independent polynomial solutions. At a strict physical fit, small perturbations by a second solution preserve the signs, positive scales and open time window, while changing any fifth direction by the same determinant argument. For these **four measurements alone** one can realize nearby fits with free initial placement and exposure. Ramp $F'$ smoothly from zero to the inferred b over a sufficiently short interval that F at the start of the tail is below the first inferred F. With $J'=F^{-2}$, $J=u$ before onset, write $J=J_\infty+W$ on the tail. Then $v=J+2Z_{\rm initial}$, so take $2Z_{\rm initial}=C+u_c-J_\infty$ and choose the time origin on 8 to give T. This freedom need not persist under other measurements.

If an independent measurement fixes b in 8's unit, four ordered directions suffice. Write $[ij]=\det(n_i,n_j)$, $s_1<s_2<s_3<s_4$, $p_i=T-s_i$, $k=1/b^2$. Form
$$
 A=\frac{[13][24]}{[14][23]}\frac{(s_4-s_1)(s_3-s_2)}{(s_3-s_1)(s_4-s_2)} .
$$
Substitution of the polynomial gives
$$
 1-A=\frac{k(s_2-s_1)(s_4-s_3)}{(k-p_1p_4)(k-p_2p_3)} .
$$
The right side increases strictly in T on $0<p_4<\cdots<p_1\le\sqrt k$. Thus T is unique if it exists. The first three directions determine a projective map from the three distinct coordinates $(W_i+k/W_i,1)$ to the three bearing lines. Its columns are $e_Z$ and $C e_Z+2L e_X$ up to a common factor. Normalize the first and check the directions and the fourth reading. In this variant the supplied slope is consumed by the fit and cannot also serve as an independent confirmation.

## Controls

Run `python3 -IBS sight.py` here. The [replay](sight.py) checks the seven return identities and uses four synthetic fits with two slopes and two clock conventions. Directions are exact rational lines, rotated relative to the reporting axes. The arrival check solves the two null legs independently and verifies the seven paired windows in 19's periods. It checks the four-direction identity, the two held returns in each fit and a changed direction that fails. These are tests of the selected windows. They do not realize the whole archive with that geometry.

With noisy readings keep all physically admissible fits and propagate their interval and directional predictions. Nearly repeated directions can give very weak constraints. At $L=0$ the polynomial loses rank. The [longitudinal counterexample](STAR.md) keeps every registered reading even while changing the motion. There a comparison of two first arrivals can separate the accounts.
