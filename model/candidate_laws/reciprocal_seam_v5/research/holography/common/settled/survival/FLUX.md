# A mass comparison from two adjacent station reports

**2a · Transfer.** [The relay](relay.py) compares visits divided by the local stationary weight and an independently calibrated count and action. [Flux.lean](Flux.lean) takes the resulting current equation as a hypothesis. Neither an admission response nor a curvature profile enters the walk. See the [registration and controls](PLAN.md) for the v5 World comparison on fork 204.

**2b · Reading.** For two consecutive interior stations the inferred mass is the drop of the depth comparison $H$ divided by the rise in $F$ below. In a region of constant flux the ratio is the same on any longer interval, by telescoping. A pressure or lapse equation is unnecessary.

## Interior conductance

Take $\theta=\pi/n$, $x=i\theta$, $0<x<x+\theta<\pi$, $u_i=\sin x$, $v_i=\cos x$ and $\lambda=(1+\cos\theta)/2$. For the lazy walk conditioned on long survival use weight $2u_i^2/n$ and outward transition $u_{i+1}/(4\lambda u_i)$. Write $F_i=-2v_i/u_i$. The product of weight and transition is $c_i=u_i u_{i+1}/(2n\lambda)$. Direct subtraction gives
$$
 c_i(F_{i+1}-F_i)
 =\frac{u_{i+1}v_i-v_{i+1}u_i}{n\lambda}
 =\frac{\sin\theta}{n\lambda}.
$$
**Why the current can be read independently.** Let $V_i$ be the signed mean visits in the source normalization and $\pi_i$ the stationary weight of the unstopped chain. Write $H_i=V_i/(\pi_i kT)$. Detailed balance gives
$$
 J=V_i Q_{i,i+1}-V_{i+1}Q_{i+1,i}
   =kT c_i(H_i-H_{i+1}).
$$
Count visits before stopping, setting the stopped receiver's departure count to zero. On every path ending above the edge the number of outward crossings less inward crossings equals the indicator of starting on or below the edge. Averaging and taking signed differences therefore recovers $J$ from the independent launch counts. This uses eventual stopping and no intervening sink. In particular a transfer at fixed total gives zero current beyond the two launches.

If $c_i(H_i-H_{i+1})=J/(kT)$ with $k=\pi/4$ and $T=1/(1-\lambda)$, then
$$
 \frac{H_i-H_{i+1}}{F_{i+1}-F_i}
 =J\,\frac{n\lambda(1-\lambda)}{k\sin\theta}
 =J\,\frac{\sin\theta}{\theta}.
$$
The last step uses $4\lambda(1-\lambda)=\sin^2\theta$. These are theorems `edge`, `scale` and `drop` in namespace V5Common.Flux. The factor at 24 intervals is 0.997146657. Positive outward current gives a positive mass sign.

**Finite conditioning.** For continuation counts $a_i$ at the chosen depth and $b_i$ one step later, put $Z=\sum_i a_i b_i$. Weight $a_i b_i/Z$ and transition $a_{i+1}/b_i$ give conductance $\tilde c_i=a_i a_{i+1}/Z$. At the same $J,k$, changing the normalization count to $\tilde T$ multiplies the ideal ratio by $Tc_i/(\tilde T\tilde c_i)$ (finite_edge and finite_drop). A next-step loss reciprocal at finite depth need not be a mean lifetime. The factor uses whatever count is actually applied.

## Why the ratio is geometric

Let $r=\sin(x/2)$ and $N=\cos(x/2)$. Then $u=2rN$, $dx/dr=2/N$ and $F_r=1/(r^2N^3)$ by differentiation (slope). In the [angular Fisher ruler](../sky/METRIC.md) let admission vary from a constant interior reference to $q=q_0(1+2\epsilon h)+O(\epsilon^2)$. Its extra radial term $dq^2/[q(1-q)]$ is second order for smooth variations. In units of the reference scale the radius coordinate changes from $z$ to $r=z(1+\epsilon h(z))$ at first order. At fixed $r$, $\delta z=-rh$ and $\delta(dr/dz)=h+rh_r$. Thus the inverse radial metric $f=(1-z^2)(dr/dz)^2 q_0/q$ to first order gives
$$
 \delta f=2r^2h+2rN^2 h_r,\qquad
 m=-\tfrac r2\delta f=-r^2(r h+N^2 h_r).
$$
If the calibrated gate gives $h=NH$, then $N_r=-r/N$ cancels the terms proportional to $H$, leaving
$$
 m=-r^2N^3 H_r=-dH/dF .
$$
Theorems fixed_radius and metric check the derivative algebra. For a smooth profile the secant is exactly its $dF$-weighted mean mass, even if the profile varies within the edge. Pointwise constancy inside a finite cell would need more information. The [geometric convention](../scatter/CUTS.md), spatial interpretation of the Fisher ruler, current normalization, and measured gate comparison remain explicit premises. Neither a count nor an action alone supplies elapsed proper time.
