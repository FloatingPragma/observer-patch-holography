# Can the observer tell a rotating array from a tide?

**2a and 2b · A conditional test for the [six ranges](../../experiments/tidal_shape/OBLIQUE.md).**
O sends light round each triangle in both senses. A difference in return phase can reveal rotation even when all six initial range slopes are zero. Three pairs of returns suffice to remove the rotation term from O's shape acceleration. Each of the [observers comparing tides](../../experiments/tidal_shape/README.md) can do this locally without carrying a common set of axes.

## Nine returns at release

O and three nearby free probes A, B and C meet the preparation conditions of the shape test, except that the probes may rotate as a group. At O's single release event, O emits three radial echoes and six pulses on ordered paths $O\to i\to j\to O$, one for each distinct pair of probes in each order. Each tip passively redirects each tagged signal upon arrival without a kick or delay. Match the tags and relay events to the same release. O records the unwrapped phase **of the local pilot** at return minus its phase at emission. Only O dates the returns. The tips need no synchronized clocks.

Assume a smooth Lorentzian description near the event, unit light speed, direct null legs, free fall and bounded curvature. Use nonrotating local coordinates along O for the calculation. Consider a family of shrinking arrays with initial positions $\epsilon X_i$, fixed independent columns $J=(X_1,X_2,X_3)$, and first tip along the forward pilot. Write $V_X=HX+WX$ with $W^T=-W$. The initial velocities are $\epsilon V_X+O(\epsilon^2)$. This allows isotropic expansion and arbitrary spin, with no first order shear. Equal fractional slopes on all six spatial ranges test the symmetric part of this assumption. They fix its quadratic form on the three columns and their pairwise differences. A common drifting range gain shifts only $H$.

## Cancellation of expansion and pilot drift

For one triangle put $A=X_i$, $B=X_j$, $a=|A|$, $b=|B-A|$, $c=|B|$ and $k=(B-A)/b$. For travel over time $O(\epsilon)$ the metric differs from its local flat value by $O(\epsilon^2)$ and the free probes have relative accelerations $O(\epsilon)$. Their effects on travel time beyond uniform motion start at order $\epsilon^3$. For a leg from $X$ to $Z$ starting at leading time $\epsilon s$, the second order time coefficient is

$$
 \frac{Z-X}{|Z-X|}\cdot[(s+|Z-X|)V_Z-sV_X].
$$

This follows by expanding the distance between the moving endpoints. Hence the return time on O's proper clock is $\epsilon P+\epsilon^2 Q_{ij}+O(\epsilon^3)$ with

$$
 P=a+b+c,\qquad
 Q_{ij}=Ha^2+k\cdot[(a+b)V_B-aV_A]+Hc(a+b).
$$

Exchanging $A,B$ cancels expansion in the difference. The middle leg contributes $H[(a-c)b+c^2-a^2]$ to that difference, cancelling the two outer terms. Skew symmetry gives $Q_{ij}-Q_{ji}=2B\cdot WA$.

Let the smooth pilot have instantaneous proper angular frequency $\omega>0$ and derivative $\dot\omega$ at release. The two phase advances are

$$
 p_{ij}=\epsilon\omega P+
 \epsilon^2(\omega Q_{ij}+\dot\omega P^2/2)+O(\epsilon^3)
$$

and the expression with $i,j$ exchanged. The same leading perimeter cancels the chirp. Thus half the difference measures a component of spin. Emission at separate events could introduce a spurious difference.

## What to subtract

Let $r_i$ be the radial echo phase. O forms

$$
 d_i=\frac{r_i}{2\epsilon},\qquad
 d_{ij}=\frac{p_{ij}+p_{ji}}{2\epsilon}-d_i-d_j,\qquad
 m=\frac{(p_{23}-p_{32},p_{31}-p_{13},p_{12}-p_{21})}{2\epsilon^2}.
$$

Form the Gram matrix $g$ with diagonals $d_i^2$ and off-diagonals $(d_i^2+d_j^2-d_{ij}^2)/2$. Use the limiting readings as $\epsilon\to0$. With $D=\omega J$ and $W X=w\times X$, they give

$$
 g=D^T D,\qquad m=(\det D) D^{-1}\Omega,\qquad \Omega=w/\omega.
$$

Indeed $m_1=\Omega\cdot(D_2\times D_3)$ and the other two components follow in cyclic order. Thus all three differences vanish at this order exactly for zero rotation. The three columns must span space. Reflection changes a choice of orientation and leaves the inferred correction invariant.

For the first direction $e_1=X_1/|X_1|$, the [spin contribution](../../experiments/tidal_shape/OBLIQUE.md#a-control-the-ranges-alone-can-miss) to the second phase derivative $Y$ is $3|\Omega\times e_1|^2-2|\Omega|^2$. Subtract

$$
 \boxed{S=\frac{m^T g m-3 (g m)_1^2/g_{11}}{\det g}}
$$

from each measured $Y$ before comparing observers or source changes. The formula uses only the returns. Even the common size parameter cancels since $g$ and $m$ both scale as $\epsilon^{-2}$ at fixed readings. With a well conditioned shrinking shape and exact apparatus the correction error is $O(\epsilon)$. These nine returns calibrate spin at release. Measuring $Y$ itself still requires the evolution of the free shape.

## Resolution and a control

Carry intervals through the formula with positive lower bounds on $g_{11}$ and $\det g$. Include the finite size remainder and all registration, phase and relay errors. In particular a directional delay of order $\epsilon^2$ can imitate a spin. For a convergent measurement require errors in the phase differences to be $o(\epsilon^2)$ and errors in the mean and radial phases to be $o(\epsilon)$. For a finite null check, if every true $|m_i|\le b$, $\operatorname{tr}g\le T$ and $\det g\ge D_0>0$, then

$$
 |S|\le 2|\Omega|^2\le 6 T b^2/D_0.
$$

Take $X_1=(44,0,0)$, $X_2=(44,117,0)$ and $X_3=(44,0,240)$ with $\omega=2$, $H=0$. In flat space $w=(0,0,1)$ and zero spin give identical initial ranges and slopes. The spinning case has $m=(-10296,0,10296)$ and $Y=S=1/4$. Reversing the spin reverses $m$ and keeps $S$. The stationary case gives $m=0$ and $Y=0$. For this shape a null reading with certified $b=1$, $T=320000$ and $D_0=9\cdot10^{13}$ bounds the absolute spin error below $2.2\cdot10^{-8}$.

Run **python3 -IBS loops.py** for [exact checks](loops.py) of the phase coefficients and correction, including reflected arrays, expansion and chirp. These are constructed controls. The [work readings at 18](../../experiments/tidal_shape/OBLIQUE.md#can-18-form-the-comparison) lack the calibrated null paths, passive relays, pilot and free shape history needed to establish this implication on level-indexed repair.
