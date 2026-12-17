# One clock compares a delay and a turn

**2b · Conditional prediction.** At the same emission event send light
in six directions, along both senses of three orthogonal axes. Match
the area of each narrow beam per unit emitted solid angle. For a freely
falling observer, the fractional return delay between the two X pulses
must agree to leading order with the **mean sideways turn toward X**
of the four Y and Z returns. Both measure the same component of the
Ricci tensor. The [source counts](opposite_light.json) predict an X to
Y limiting ratio from **.7455 to .7542** under the fresh central calibration.
A reversed drive reverses both signs. This is a forecast for a new
optical measurement. The counted fork supplies no such light paths.

[Decoder](opposite_light.py) · [Independent flight and acceleration controls](test_opposite_light.py) · [Area and clock conventions](../../research/holography/common/settled/raytensor/matter/POLE.md)

## What to compare

Use a smooth metric of signature $(-+++)$, a geodesic sender with unit
velocity $u$, and unique short null paths. Each outgoing beam reaches
a transverse screen of measured proper area per emitted solid angle
$r^2$. Return the labelled signal immediately from that event along
a null leg to the sender. Let $t_e$ be the displayed interval to
reception and $s_e$ the unit direction **toward** the reply in the
receiver sky. One smooth clock with positive rate and a common angular
calibration suffice. Form

$$
 D_X=\frac{t_X-t_{-X}}{(t_X+t_{-X})/2},\qquad
 B_X=\frac{s_X-s_{-X}}{|s_X-s_{-X}|}
     \cdot\frac{s_Y+s_{-Y}+s_Z+s_{-Z}}4 .
$$

With $R(u,X,u,X)=-1$ in unit de Sitter space,

$$
 D_X=B_X+O(r^3)=\frac{r^2}{3}\operatorname{Ric}(X,u)+O(r^3).
$$

Only a relative area calibration is needed to match beams. Taking
$D_X/D_Y$ or $B_X/B_Y$ also eliminates the common length unit when
the leading Y term is nonzero.

**Proof.** Use normal coordinates at emission, with reflection point
$P=\lambda k$, $k=u+e$, and arrival $T=\tau u$ in proper time. The
transverse Jacobi matrix divided by $\lambda$ is identity minus
$\lambda^2R(\cdot,k,\cdot,k)/6+O(\lambda^3)$ on the two screen axes.
Thus $r=\lambda-\lambda^3\operatorname{Ric}(k,k)/12+O(\lambda^4)$.
Twice the world function for the return leg is

$$
 (T-P)^2-\tfrac13 R(T,P,T,P)+O(r^5)=0 .
$$

Consequently $\tau=2\lambda-2\lambda^3 R(u,e,u,e)/3+O(r^4)$.
The last cubic term is even under reversal. The difference of the two
null Ricci readings is $4\operatorname{Ric}(X,u)$. Smooth clock
regraduation cancels from the leading fractional delay.

For $i\perp e$ in the spatial triad, contract the arrival derivative
of the world function with the parallel translate of $i$. Its normal
coordinate components are
$i+\tau^2 R(\cdot,u,i,u)^\sharp/6+O(r^3)$ by the radial Jacobi
expansion. The transverse arrival covector then gives

$$
 -\frac{\tau\lambda^2}3R(i,k,u,k)
 -\frac{\lambda\tau^2}6R(e,u,i,u)+O(r^4)
 =-\tfrac23r^3 R(i,e,u,e)+O(r^4).
$$

Reverse the incoming momentum and divide by its energy
$r+O(r^3)$. Each antipodal pair adds, and summing the Y and Z terms
contracts to $\operatorname{Ric}(X,u)$. Smooth rotation of the
receiving triad contributes only at order $r^3$ since the six arrivals
differ by $O(r^3)$. This proof allows unrestricted Weyl curvature.

**A simpler bearing test without screens.** On separate trials match
the six returns at one displayed date instead of matching their areas.
The same null equation gives $\lambda=\tau/2+O(\tau^3)$ on every arm.
Thus $B_X=\tau^2\operatorname{Ric}(X,u)/12+O(\tau^3)$ and the same
X to Y ratio follows using directions alone. One common rotation of
the six receiving directions cancels exactly. This comparison cannot
measure a delay because reception dates coincide by selection.

## 2a · What fixes the predicted sign?

On v5 Level 202 run `20261216-v5-r13952-02`, shot 0, World fork 204,
reuse the [equal-gain](../../research/holography/common/settled/raytensor/matter/EQUAL.md)
A,C preparation, D,B signs and H's active or blank journal. The
[paired counts](../../research/holography/common/settled/raytensor/matter/equal.json)
are simulated follow-ups. The decoder verifies the opening manifest.
Let $d=7/128$, $E=d^2/36$ for the positive drive. For each filter, the signed fraction of
plus-only minus minus-only answers, including every offer in the
denominator, times $108/d^2$ estimates $S=|b|^2$ in the sharp survey.

For geometry alone, compare two independently admitted pilot scores,
one at $y$ and one at the centre. The original H journal stays intact.
With the [registered gate](../../research/holography/common/settled/raytensor/UNIFORM.md)
the controller shift is $-t=-E(b\cdot y)^2/28$. The decoder checks
the trace by summing this contrast on three axes at pilot radius
$3/4$. All six filters satisfy $(3/4)n^0=15/16<1$ in the
[open survey window](../../research/holography/common/settled/scopes/Window.lean).
These are detector settings, distinct from the optical screen radii.
Confirm two independent answers on agreement and retry a split.
With coincidence fraction $z\sqrt{1-|y|^2}/2$ and fair replacement
otherwise, the opening rate is

$$
 Q=\tfrac12-\frac{z\sqrt{1-|y|^2}\,t}{1+4t^2}.
$$

The proposed spatial ruler is $2Q$ times the unit round metric.
At the centre $Q=1/2$, $dQ=0$, so its half scalar curvature excess
is $-2\Delta Q=zES/7$. Require these intrinsic cuts to represent
the same event in common units of radius $a$, with vanishing or
corrected extrinsic terms. Gauss then identifies the excess with
$a^2G(n,n)-3$. For $n_\pm=(5u\pm3X)/4$ subtraction gives

$$
 a^2\operatorname{Ric}(X,u)=\frac{zE}{7}J_X,\qquad
 J_X=\frac4{15}(S_+-S_-).
$$

Only two normal readings enter each component. The full
[ten-normal implication](../../research/holography/common/settled/raytensor/Completion.lean)
would also need action and duration calibration. Here the odd part
alone uses the central curvature, without assuming a field equation
at the reflection events.

The three $J$ values
are .60007, .80023 and −.00007 within .00199 each using the original
simultaneous sampling bounds. Independent fair input is compatible
with zero. Sharing a discard coin within a pair preserves single-copy
retention but would give a ratio .1869–.1881 if processed identically.
At the ideal $z=4/(3\pi)$, both leading readings are
$1.679\times10^{-6} J_X(r/a)^2$.

**Control and limits.** The tests solve null intersections independently
in $g=[1+c(t+v\cdot x)^2]^{-2}\eta$ for both signs of an exaggerated
$c$ and $v=(.6,.8,0)$. A spinning sky and nonlinear clock recover
$4cv/3$ after division by $r^2$. Holding the sender at coordinate rest
accelerates it and separates the two answers. The leading comparison
requires differential radius and prompt-delay errors $o(r^3)$ in
fixed units and angular errors $o(r^2)$, or explicit finite bounds.
The filter boosts, central ruler, clock conversion and physical
launches remain hypotheses. This tests a local flux, leaving static
mass, an inverse-square force and a radial light path open.

**Why one finite radius cannot settle the test.** Even a complete
central curvature tensor leaves this freedom. Pick six prompt returns
at the same short date with positive beam radii $r_e$. Multiply the
metric by $\exp(2h)$ with smooth disjoint bumps near the reflections,
$h(P_e)=\log(r/r_e)$. Their supports can miss the sender, the emission
neighbourhood and the six spacelike cuts. Null paths and received
directions stay fixed while beam radii all become $r$. The matched
delay is then zero at this radius despite a nonzero limiting coefficient.
The test checks the supports and scales in the example above. This
control permits unrestricted smooth extensions. A bound on the
remainder or a shrinking survey in one fixed geometry is essential.
In particular no unchanged source law away from the centre is assumed.

Replay from the repository root with
`python -m model.candidate_laws.reciprocal_seam_v5.openwave.row_27.opposite_light`
and pytest on `test_opposite_light.py`.
