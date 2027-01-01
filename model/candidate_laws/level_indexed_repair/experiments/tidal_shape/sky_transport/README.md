# A passing observer compares three directions at each crossing

**2a and 2b · Conditional comparison for OW-26 and OW-27.**
At two crossings a passing observer and each stationary observer
measure three angles apiece. They can predict the change of
bearing of a separate light ray and the ratio of pulse spacings.
The stars used at one crossing can be different from those at the
next. No pilot phase, duration, speed or azimuth enters the input.

Keep a static spherical description with positive clock rate $N$
and areal radius $R$. Use one identified freely falling timelike
observer on a single oblique geodesic. It must measure its own
sky. Unlike the [four-source test](../../flight_kinematics/README.md)
of changes between appointments, the two views compared here are
at **one event**. Only the radial speed component and the magnitude
of transverse motion matter. Unlike the [stationary shape test](../STATION.md),
this uses motion of the passing observer. The first predictions
allow nonzero optical traces and require no entropy or field equation.

## At one meeting

The station identifies two opposite radial light directions $+,-$
and a third distinct direction $3$. Match the very same local null
rays at the passing observer. Use propagation directions throughout.
Let $D_{ij}$ be the station's $1-\cos\theta_{ij}$ divided by the
passing observer's value. For each ray let $d_i$ denote its energy
in the passing frame divided by its energy at the station. Taking
the inner product of the two null vectors in either frame gives
$D_{ij}=d_i d_j$. This cancels both unknown ray energies.

Write $X=D_{+-}$ and $t=D_{+3}/D_{-3}$. In the station frame the
passing four-velocity has time component $\gamma$, radial component
$u_r$ and transverse magnitude $p$. Since $d_\pm=\gamma\mp u_r$,
the two local readings are

$$
 p^2=X-1,\qquad \gamma^2=X(2+t+t^{-1})/4 .
$$

The first uses only the opening angle between the radial rays in
the moving frame. Antipodality alone at the station does not tell
the observers which line is radial. They must identify that line
independently.

## What A predicts for B

Use conservation of energy and angular momentum per unit rest mass,
$N\gamma$ and $Rp$, along the same free trajectory. Require $p>0$.
Thus

$$
 r=R_B/R_A=p_A/p_B,\qquad n=N_B/N_A=\gamma_A/\gamma_B.
$$

* Withhold an independent direct oblique light ray. For that
  **same ray** at the two matched shells, recorded in the
  stationary frames, $R\sin\theta/N$ is conserved. The observer
  on B's shell should report $\sin\theta_B/\sin\theta_A=n/r$.
  Identify the inward or outward branch separately. This tests
  an endpoint bearing. It gives no image position without further
  angular data.
* Two marked pulses on the same stationary route should give
  reception spacing divided by emission spacing $n$ on clocks in
  matched proper units. Check that handling delays do not change
  between pulses. A clock origin shared across stations is unnecessary.
* If B is outward and $n>1$, then on a smooth increasing-radius
  branch a resting release somewhere between A and B falls inward.
  Its initial proper radial acceleration is $-d\log N/ds$ for
  proper radial distance $s$. The integrated sign does not give
  the acceleration at either endpoint.

The ratios must agree for a second free traveller between the
same stationary shells, even if its angular momentum and energy
differ. Translating directly from A to C must agree with going
through B. Composition alone also holds for a forced traveller.

## What another crossing buys

On the additional [zero optical trace branch](../BAND.md), take
$R_A$ as unit and $W(r)=1-2\mu/r-\lambda r^2>0$. For two
distinct outer markers compute

$$
 Z_i=\frac{n_i^2-1}{1-1/r_i}
 =h-\ell r_i(r_i+1),\qquad
 h=2\mu/W(1),\quad \ell=\lambda/W(1).
$$

Two points determine the line. Require $1+h+\ell>0$. Divide
$(h/2,\ell)$ by $1+h+\ell$ to recover $(\mu,\lambda)$.
A further marker D needs only the passing observer's opening
angle of the opposed radial rays to supply $r_D$. Withhold the
third ray there. Predict $n_D^2=W(r_D)/W(1)$, its light sine
ratio $n_D/r_D$, and the release
$R_A d^2R/d\tau^2=-\mu/r_D^2+\lambda r_D$ at rest.
The last measurement needs its own calibration of proper
duration relative to $R_A$. An independent source and coupling
remain necessary for the unfitted force law.

## Which alternatives survive?

Run **python3 -IBS sky.py**. On the [constructed skies](sky.py)
A, B and C have radius ratios 1, 2, 3. A and B have equal clock
rates despite a nonconstant lapse. The squared ratios from A to
C are 9 for radius, $27/32$ for clock intervals and $3/32$ for
the light sines. At D the held squared clock ratio is $527/512$
and the signed release is $5/978$.

A radial kick before C can leave $p_C$ unchanged. Both the
inferred clock ratio and the predicted light bearing then miss,
even though direct and indirect translations agree. There is a
stronger rival. Multiply the metric by a smooth positive radial
factor $a^2$ and force the passing observer to follow its old
curve. All local angles and light paths agree because conformal
rescaling preserves them. Both $N$ and $R$ multiply by $a$.
The pulse spacing prediction in fixed proper units then misses
by $a_C/a_A$. This requires an independent clock comparison or
evidence for free motion. The observed [returns at 18](../loops/README.md)
give contact orders. A travelling observer with matched null
bearings and the requisite free motion remains to be established.

## Resolution

Propagate intervals for each measured $1-\cos\theta$ through
the positive ratios. An angle error of $b$ radians adds at most
$b$. The minimum of $2+t+1/t$ is at the allowed $t$ closest to
one. If the actual two station directions lie within Euclidean
unit-vector error $\delta<1$ of the intended radial directions,
each Doppler factor differs from its radial value by at most
$\gamma\delta$. Thus bound $\gamma^2$ by dividing the ideal
formula's lower and upper limits by $(1+\delta)^2$ and
$(1-\delta)^2$ respectively. Enlarge the interval for $p^2$
by $4\delta\gamma_{\max}^2$ at both ends, since each factor
is bounded by $2\gamma$. Reject unresolved transverse motion.

At $10^{-6}$ error in each cosine and each radial direction,
the synthetic squared sine ratio from A to C lies between
0.09372999 and 0.09377001. Near radial motion can make the
radius comparison unresolved. For the additional line inversion
require both $r_i-1$ and the separation of the two abscissas
bounded away from zero. Include any physical departures from
the optical trace hypotheses before using that inversion.
