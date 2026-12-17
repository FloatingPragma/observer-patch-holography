# Curvature from one clock and free reflections

**2b · Result.** The cubic term of a co-launched mirror's radar range is a timelike tidal measurement. The linear term supplies the speed. This substitutes for the area-controlled clock in [the reversal theorem](../matter/REVERSAL.md) and recovers full local curvature with twenty directions across five velocities, using no areas. Relaunching along the same observer also gives a test of clock calibration. A finite comparison using only the order of stamps can exclude *every* monotone relabelling of a flat free-flight clock.

**2a · Status.** The fork predicts a signed cubic coefficient under the proposed calibration. The echo stamps here are independent geometric controls. The archive has no identified freely released optical reflectors. The missing premise is a physical identification of the launch, free paths, prompt two-way signals and clock comparisons in those same preparations.

[Five frames with unknown rates](ISOTROPY.md) · [Two-launch result from coincidence counts](COMMUTATOR.md) · [Stationary cone control](CONE.md)

[Plan](PLAN.md) · [Finite bounds and relaunch](finite.py) · [Forecast and metric simulations](record.py) · [Receipt](receipt.json) · [Tests](test_record.py)

## A single directional comparison

At O let a freely falling observer of future unit tangent $n$ meet a free reflector of tangent $\gamma(n+ve)$, $e$ a unit rest direction and $0<v<1$. Set the observer's own proper clock to zero at O, in units with light speed one. Match each tagged pulse $t_-$ to its immediate reflected return $t_+$ from the reflector. Work in a smooth convex normal neighbourhood with unique unbroken null legs. Write $T=(t_++t_-)/2$ and $d=(t_+-t_-)/2$. Then with the [pole sign convention](../matter/POLE.md),
$$
 d=vT-\frac{v(1-v^2)}6 K T^3+O(T^4),\qquad K=R(n,e,n,e).
$$
In particular the measurable limit $d/T$ supplies $v$ individually. No synchronized mirror clock, prescribed launch speed, angular area or spatial distance enters.

**Proof.** In normal coordinates the two endpoints are $tn$ and $z(n+ve)$ for an unknown $z$ proportional to the mirror's proper time. The metric on tangent $w$ at $x$ has quadratic term $-R(w,x,w,x)/3$ by the radial Jacobi equation (the first correction to parallel transport of the differential of exp is $-R(w,x)x/6$). The straight segment between the endpoints computes the geodesic action through quartic order. Its path correction is cubic since the connection is linear to leading order, and the flat first variation vanishes at fixed endpoints. Along the segment its tangent wedged with position is constant. Thus null separation gives
$$
 0=-(z-t)^2+v^2z^2-\tfrac13 K v^2z^2t^2+O(z^5).
$$
Both roots are simple after dividing by $z^2$ and using $t/z$. They give
$t_\pm=z(1\pm v)\mp K v(1\pm v)^2 z^3/6+O(z^4)$.
Eliminating $z$ gives the formula. Independent of this derivation, the 4D control below integrates timelike trajectories and solves both null equations.

## Clock calibration from new releases

Write $m=(1+v)/(1-v)>1$. In central proper time the local return map at any new launch is
$$
 f(s)=ms-Km(m^2-1)s^3/12+O(s^4)
$$
for a send $s$ after that launch. Suppose the observer actually displays $u$ with true proper time $t=\chi(u)$, common to all trials, smooth and increasing with positive derivative. At launch $a$ in display coordinates let $g_a$ send a displayed stamp to its displayed return. Then $\chi(g_a(u))=\chi(a)+f(\chi(u)-\chi(a))$. At $u=a$,
$$
 m=g_a',\qquad L(a)=\chi''/\chi'=-g_a''/[m(m-1)],\qquad
 K\chi'^2=-2\left[\frac{\mathcal S g_a}{m^2-1}+L'-L^2/2\right],
 \qquad \mathcal S g=g'''/g'-\tfrac32(g''/g')^2 .
$$
These follow by three differentiations. $L'$ differentiates the inferred $L$ **across launches**. A sweep of local launches on an interval therefore fixes the clock up to a common positive scale and origin, by integrating $L$. Its sign test for $K$ is independent of the remaining scale. Every speed and bearing must return the same $L$. A variable apparatus delay or non-geodesic motion violates the premise. Neither discrete visit order nor a few isolated derivatives imply a smooth sweep.

One epoch has an exact ambiguity. For constant positive sectional curvature $\kappa=h^2$ all co-launched return maps obey
$\tanh(ht_+/2)=m\tanh(ht_-/2)$, as follows from the finite law below. A single nonlinear retiming flattens **all** of them, even at different speeds. For negative curvature substitute tangent and $h=\sqrt{-\kappa}$. This motivates a second epoch on the same unreset clock.

### A finite order-only rejection of flat free flight

Launch two independent mirrors A and B at different times along one central geodesic, each with its own arbitrary speed. Read a lowercase letter as its forward echo map and a capital as traversing a stored comparison backwards. In flat space the maps in proper time are affine, $t\mapsto a_i+m_i(t-a_i)$. Hence the paths
$$
 U=\mathrm{ABab},\qquad W=\mathrm{B}\,U\,\mathrm{b}
$$
read **left to right** are translations (their slopes multiply to one). They commute, including after conjugation by any one increasing relabelling of that clock. A constant private processing wait on either inertial mirror gives another affine map, so it cannot rescue flat motion when the order test fails. The flat affine maps extend monotonically to the whole line, so the comparison remains necessary even when only parts of the curves are visible.

Bound the ends of $UW$ and $WU$ starting at one stamp. For a lower chain, take a stored pair whose input is strictly earlier than the current bound, advancing to its output. For an inverse step the return is input. Reverse the inequality for the upper chain. Monotonicity brackets each end. All inequalities must survive stamping errors. This costs forty matched pairs without requiring any exact rendezvous, backwards signalling or known rate. Disjoint brackets refute the entire flat class just specified.

The generator chooses neighbouring query points using the exact curves. In a physical trial one would search the logged pairs for strict brackets. Missing coverage is inconclusive. The two curves must apply to the same undisturbed launches throughout.

The synthetic controls use launches at 0 and .1, slopes 1.5 and 2.5, start .6 and uncertainty one tick of $2^{-26}$. The comparison uses only order after allowing for that error. Rounded outwards in the generating clock,

| Sectional curvature | UW | WU |
|---|---|---|
| $+1$ | [.890496,.890504] | [.889472,.889480] |
| $0$ | [.862496,.862504] | [.862496,.862504] |
| $-1$ | [.838418,.838424] | [.839212,.839219] |

The reader rejects flat free flight on the two curved examples. The ordering here does not prove a general sign theorem. Independent retimings for the two releases defeat this test. A shared clock with increasing precision is distinct from separate runs whose time axes can be independently reset.

## Finite curvature and an unseen receipt

Assume the time–direction plane lies in a totally geodesic surface of constant sectional curvature $\kappa=-K$, as it does in a space form. Put $S_\kappa(t)=\sinh(\sqrt\kappa t)/\sqrt\kappa$ for positive curvature, $t$ for zero, or $\sin(\sqrt{-\kappa}t)/\sqrt{-\kappa}$ for negative. On the outgoing branch
$$
 S_\kappa(d)=v S_\kappa(T).
$$
Indeed in static coordinates $-F\,dT^2+dx^2/F$ with $F=1-\kappa x^2$, radial null times give $d=\int_0^x du/F(u)$, so $x=S_\kappa(d)/S_\kappa'(d)$. The conserved energy of the free mirror is $\gamma$ per unit rest mass. Hence $\dot d^2=1-(1-v^2)F$ in $T$, giving $(dS_\kappa(d)/dT)^2=v^2+\kappa S_\kappa(d)^2$ and the displayed relation with zero initial distance.

For two pairs with $0<d_1<T_1$ and $0<d_2-d_1<T_2-T_1$, set $V_i=S_\kappa(d_i)/S_\kappa(T_i)$. On the principal branch $\sqrt{-\kappa}T_2<\pi/2$ for negative curvature, $V_2/V_1$ strictly decreases with $\kappa$. Its log derivative in $h=\sqrt\kappa$ is the increment of $x\coth(hx)$ on the distance interval minus its increment on the longer, right-shifted time interval. This function is increasing and strictly convex by differentiation. For $h=\sqrt{-\kappa}$ the corresponding $x\cot(hx)$ is decreasing and strictly concave, and $h$ decreases with $\kappa$. Thus there is at most one solution. When it exists, the sign of $d_2/T_2-d_1/T_1$ gives the sign of $\kappa$. The speed follows from either pair.

Given only the third send $s$, solve $S_\kappa(d)/S_\kappa(s+d)=v$ for the return $s+2d$. The left side increases in $d$ with derivative $S_\kappa(s)/S_\kappa(s+d)^2$, decreases in $s$ and decreases in $\kappa$ by the same log derivative argument. This brackets a genuinely unseen stamp.

In the [finite controls](finite.py) each absolute stamp, including launch, has error at most $\delta=2^{-38}$ so $T$ has error at most $2\delta$ and $d$ at most $\delta$. For $|\kappa|\le2$ and times up to 1 the sine series through degree 23 has tail bounded by $2^{12}/25!/(1-2/(26\cdot27))<10^{-21}$. Floating search only proposes endpoints. Rational endpoint inequalities certify bounds on curvature, speed and the held return given the integer stamps. At sends .075 and .15 in the positive example this gives $[.9999999819,1.0000000164]$. At send .30 the predicted return is in $[.9610278471,.9610278509]$, observed .9610278491. Flat and negative examples pass their own forecasts.

A constant proper wait .0002 or constant proper acceleration .02 in flat space fits the first two samples with apparent curvature about $-.0682$ or $+.2296$. Both miss the third. A freely moving mirror in $F=1-x^2+2x^4$ likewise misses despite the same central curvature as the positive example. Two exact countercontrols pass even infinitely many replies. In flat space use $x(T)=\operatorname{asinh}(v\sinh(hT))/h$, a timelike path with zero acceleration at launch, or have the inertial mirror wait proper duration $[f_\kappa(s)-ms]/\sqrt m$ after each received pulse, where $f_\kappa$ is the desired positive-curvature return. This duration is positive since $\operatorname{atanh}(mz)>m\operatorname{atanh}z$ on the domain. Continuing free fall, independent promptness and matched replies are essential.

### Finite resolution without the space-form assumption

Given three increasing radar times $T_i$, solve for $v,a_3,a_4$ in $d_i/T_i=v+a_3T_i^2+a_4T_i^3$. If $|d^{(5)}|\le M_5$ throughout the sample interval from launch, each right side has additional error at most
$3\delta/T_i+M_5T_i^4/120$.
The first term uses the errors above and $|d'|<1$ for monotone receipt pairing. Multiply by the entrywise absolute inverse to bound errors in $v,a_3$. In $K=-6a_3/[v(1-v^2)]$ check endpoints and the interior maximum of the denominator at $1/\sqrt3$, requiring $v$ bounded away from 0 and 1. Noise amplification at short times scales as $\delta/T^3$ at fixed sampling ratios. Insufficient regularity makes a finite point inference ambiguous.

For a control with $F=1-\kappa x^2+b x^4$, $|\kappa|,|b|\le2$, write $y=d'$. Then $x'=Fy$, $y'=-(1-v^2)FF'/2$. For $|x|\le.1$, $|y|\le1$, bound coefficients by those of $P=1+2x^2+2x^4$ and $U=PP'/2$. Thus $M_5\le[(Py\partial_x+U\partial_y)^3U]\big|_{x=.1,y=1}<85$. Up to $T=.09$, $|x|$ stays below .1 since $P(.1)\cdot.09<.1$. The numerical test takes 100, sends .003, .006, .009 and $\delta=2^{-35}$, bracketing $K$ within intervals of width below .066 for $\kappa=-1,0,1$ and $b=0,2$. This interpolation calculation uses floating arithmetic. The bound belongs to that controlled family. The simulated 4D examples below have no certified fifth derivative bound.

## From directions to an open spacetime

Three orthogonal directions give $C_n=\sum_e K_n(e)=\operatorname{Ric}(n,n)$. A matched set of ten such normals gives Ricci by [the same quadratic decoder](../panel.py). Even seven suffice for $\mathcal R=8\sum_{i=1}^6 C_i/9-28 C_0/3$. Thus $\mathcal R/12$ and $D_n=C_n+\mathcal R/2=G(n,n)$ are determined without any area input. With raw paired readings and $\mathcal R^\pm$ from these traces the half difference of $G(n,n)$ is exactly $(C_n^+-C_n^-)/2+(\mathcal R^+-\mathcal R^-)/4$. This gives a direct test of [the proposed action balance](../matter/BALANCE.md) against $30L_n^*$ in its units, including a trace change. The [small-ball result](../matter/POLE.md) then *predicts* the fixed-volume area coefficient. This is a geometric consequence separate from testing the entropy identification. In [Reversal](../matter/REVERSAL.md) use the measured $C_n^\pm$ directly. The conformal matching of paths, proper rate ratio and its four first derivatives remain separate premises for [the field equations](../matter/Reversal.lean).

Even the relative frame angles have a clock test. When co-launched probes can also serve as central observers on repeat trials, each directed slope gives $-g(n_i,n_j)=(\sqrt{m_{ij}}+1/\sqrt{m_{ij}})/2$. A nonsingular tetrad of such probes fixes the Gram reconstruction up to a common Lorentz isometry. Additional probes check reciprocity, unit norms and rank four. For example in one rest frame, two speeds $v_i,v_j$ and their mutual Lorentz factor $\gamma_{ij}$ give the directional cosine $(1-\gamma_{ij}/(\gamma_i\gamma_j))/(v_iv_j)$. No joint time zero is needed beyond the matched launch. The physical roles, agreement of local units for curvature, repeatability and common events still need to be established.

Ricci alone misses Weyl. A product of a Lorentzian and a Riemannian two-surface, each of curvature 1.5, matches all Ricci readings of curvature .5. Its principal directions give apparent $\kappa$ of 1.5, 0, 0 by the finite test. To test unrestricted point curvature, use [the rotation-free frames](../matter/VACUUM.md), with XY denoting a normalized sum.

| Frame | Free-mirror directions |
|---|---|
| 0 | X, Y, Z, XY, XZ, YZ |
| 1 | Y, Z, XY, XZ, YZ |
| 4 | X, Z, XZ, YZ |
| 8 | X, Y, XY |
| 9 | X, Y |

Each $K$ is the evaluation on $n\wedge e$ of a symmetric six-by-six form. Its 21 entries obey one cyclic identity. The [exact test](test_record.py) inverts that identity and the twenty displayed rows over the rationals. Its maximum row sum on measurement errors is $9532513/281520$. Equal readings $-\kappa$ force the full space-form tensor at the event, and errors bounded by $\delta_K$ about that target bound each reconstructed component by $33.87\delta_K$ about the target. Twenty linear scalar readings are minimal for unrestricted algebraic curvature in one common clock unit. With an independent rate for each frame, [four further reciprocal readings](ISOTROPY.md) identify the rate ratios on nonzero shared planes. The resulting 24 readings are minimal for the positive space-form test in that class. Constant-curvature form everywhere on a connected open domain forces constant $\kappa$ there by contracted Bianchi. Positive $\kappa$ then gives local de Sitter geometry by integrating the radial Jacobi equations. A finite sample yields only the tested point constraints. The direction of expansion of a material congruence requires tracking the same bodies at different epochs.

## A signed forecast on fork 204 and separate controls

The [Level 202 manifest](../../../../../../cloud/receipts/level202-r13952/manifest.json) for v5 World job 20261216-v5-r13952-02, shot 0, hashes to e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a. The [one-bit follow-up](../cone/BIT.md) matches the sign kept by D (1600534782) to the D, B or blank mark kept by H (1600534556) after the opening. The reader verifies both that manifest and the [count file](../cone/bit.json), then recomputes the calibrated trace-reversed response $U$ and its inherited sampling uncertainty. For the [calibrated sharp branch](../matter/BALANCE.md) at $x=1/(189\pi)$ in unit-radius time the half difference of **raw** Ricci readings is $xU$. At common measured speed $v=.5$ the predicted half difference of the three-axis mean cubic coefficient is $-v(1-v^2)xU/18$. With unequal speeds first divide each cubic by its own $v(1-v^2)$.

| Conditional coefficient in millionths | Rest | Tilt 10 |
|---|---:|---:|
| Sharp | $-35.073\pm.150$ | $-48.134\pm.150$ |
| Independent fair mixture | $-52.617\pm.150$ | $-75.554\pm.150$ |

The mixture uses the proposed linear trace-reversed response. The exact nonlinear sharp-pole result applies only to the calibrated sharp branch. Shuffling destroys the source calibration, reversing the apparent sign at rest. These bounds propagate shot errors alone. The pairing, gain conversion across frames, clock units and gravitational coupling are supplied. No echo was inferred from a repair rank or from a source count alone.

For a separate numerical calibration take $g=P^{-2}\eta$ with
$P=1+[\eta(X,X)\pm x(pX)^2]/4+0.1(X^0)^3$ and $p=(1,.6,.8,0)$. At O, $dP=0$, so $\operatorname{Ric}=2P''+\eta\Box P=3\eta\pm x p\otimes p$. The two metrics agree in value and first derivatives there. They need not solve the field equations off O. Integrate the central and mirror geodesics, intersect both straight null legs with the central path and keep only six integer timestamps per direction. At the eleven velocities the recovered contractions have maximum error below $5.2\cdot10^{-6}$. With the common pole ratio 1 and zero ratio derivatives, the ten pairs predict .00231154 for the held odd contraction, against .00231113 from its own stamps. The inferred potential and force are 3.0000041 and $-1.17\cdot10^{-6}$, against 3 and 0. Changing the cubic in $P$ alters the stamps while preserving the pole test. This checks the geometric reader independently of activation counts.

Replay from the repository root with the following commands.

    r=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor.radar
    .venv/bin/python -B -m "$r.record"
    .venv/bin/python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$r.test_record"
