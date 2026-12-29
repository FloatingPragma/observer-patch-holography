# Two targets can weigh a massive beam in units of its energy

The [two-target comparison][paper] has an inverse even for a massive projectile. Two distinct targets suffice to determine the common transverse scale, the projectile mass divided by beam energy, and both target masses in the same units. The third target can test a prediction.

**Scope.** This is an inverse calculation for measured track pairs. At 32676884, [two selected readings][paid] fit a massive encounter. The full panel rejects that interpretation. No electron or absolute mass is identified here.

## What observers would measure

Use a common inertial frame, the same projectile mass $\mu$ and energy $E$ on both targets, and massive targets initially at rest. Require nonzero incident momentum, isolated elastic events and the same transverse calibration for all tracks. Use the existing four-pair test separately on each target to recover the raw coefficients $(h_i,f_i)$. Carry all unresolved direction assignments through the test. The derivation below is for a single resolved pair of curves with $0<h_1<h_2$.

Let $c>0$ denote the unknown squared transverse multiplier. Define

$$
a=1/h_1,\quad b=1/h_2,\quad g=a-b,\quad w_i=(f_i-h_i)/h_i^2,\quad D=(w_1-w_2)/g,\quad L=b+2w_2.
$$

These numbers come entirely from the two measured curves. Write $t=1/(2c)$ and $\rho=(\mu/E)^2$. The [existing shape equation][lean] at $z=1/h$ is

$$
w(z)=\frac{\rho}{2t}(z-t)^2-\frac t2,\qquad 0<t<b,\quad 0\le \rho<1.
$$

## Why only one calibration survives

Set $r=b-t>0$. Subtract the two shape equations, then use the second equation on its own. This gives

$$
D=\frac{\rho}{2t}(g+2r),\qquad L=r+\frac{2Dr^2}{g+2r}.
$$

Hence $D\ge0$ and $L>0$. The right side of the second equation increases strictly from zero to infinity on $r>0$. Its derivative is $1+4Dr(g+r)/(g+2r)^2$. There is just one positive root,

$$
r=\frac{2L-g+\sqrt{(g+2L)^2+8DgL}}{4(1+D)}.
$$

Equivalently, the quadratic $2(1+D)r^2+(g-2L)r-gL=0$ has roots of opposite sign. Reject $r\ge b$ or a recovered $\rho\ge1$. With $t=b-r$ the readings are

$$
c=\frac1{2t},\qquad \frac{\mu}{E}=\sqrt{\frac{2tD}{g+2r}},\qquad
\frac{M_1}{E}=\frac{t}{g+r},\qquad \frac{M_2}{E}=\frac{t}{r}.
$$

Substitution recovers the second shape and then the first by the difference equation. This proves existence and uniqueness at the coefficient level on the stated domain. The case $D=0$ reduces to $r=L$ and the massless calibration $c=-1/(4w_2)$. Coincident targets give no such determination.

## A third target can now challenge the result

Freeze $c$ and $\rho$. For a new target, given its first coefficient $h_3$ predict the second before comparing it with the data,

$$
f_3=h_3+h_3^2\left[\frac{\rho}{2t}(1/h_3-t)^2-\frac t2\right].
$$

**Two unordered pairs suffice on the third target.** Write $f(h)=\rho/(2t)+(1-\rho)(h-th^2/2)$ and $V_h(x)=x(h-xf(h))$ for the squared transverse reading at target share $0<x<1$. The observers know only the pair of shares $\{x,1-x\}$ and the measured value. Require distinct unordered share pairs.

For $0<h<1/t$, the derivative $f'(h)=(1-\rho)(1-th)$ lies strictly between zero and one. Thus $V_h(x)$ increases strictly with $h$ for each fixed $x$, and both $f(h)$ and $h-f(h)$ increase. If $h<k$ both fitted two events, they would have to swap the track identities at each event. This gives two distinct roots inside $(0,1)$ of

$$
P(x)=V_h(x)-V_k(1-x).
$$

Its quadratic coefficient $f(k)-f(h)$ is positive. Two interior roots would require $P(0)=f(k)-k>0$ and $P(1)=h-f(h)>0$, impossible since $k-f(k)>h-f(h)$. Thus at most one target coefficient survives. Test existence by enumerating the four assignments, retaining only physical solutions of the known shape equation. The target ratio is then $th/(1-th)$.

One event can be ambiguous. With $c=1/2$ and $\rho=0$, we have $t=1$ and $f(h)=h-h^2/2$. A squared transverse reading of $16/75$ at unordered shares $\{1/3,2/3\}$ fits $h=4/5$ at $1/3$ and $h=3/5$ at $2/3$. Thus two pairs are necessary in the worst case.

Freeze the unique curve after the first two pairs. For each further measured unordered share pair predict the set $\{V_h(x),V_h(1-x)\}$ before checking the transverse reading. Keep the independent comparison of transverse calibration between settings. Changing that calibration can counterfeit a massless result, as in the original control.

**Finite resolution.** Require the measured intervals to resolve $g>0$. Intersect the input ranges with the physical inequalities above. At fixed $L$ the root decreases with $D$ and increases weakly with $g$. It increases with $L$. Conservative root bounds use $(L_{\min},D_{\max},g_{\min})$ and $(L_{\max},D_{\min},g_{\max})$. Propagate the full intervals, including $b$, through $t$ and the mass ratios. If $r$ or $t$ can approach zero, the corresponding ratios or scale may be unresolved. Keep separate assignment branches. A finite uncertainty band containing zero incident mass gives an upper limit.

## Exact synthetic checks

Using the [existing unordered-prong generator][code], the pairs $(5/8,5/8)$ and $(5/4,35/36)$ yield $g=4/5$, $D=2/9$, $L=4/9$ and $r=2/5$. Thus $c=5/4$, $\mu/E=1/3$, $M_1/E=1/3$ and $M_2/E=1$. The inverse also passed 360 exact rational trials, each recovering the third target from the first two unordered pairs and agreeing with the original three-target calculation. All 720 remaining transverse readings matched their predicted sets. An extra 6,771 pairs of events tested the two-event argument on targets lighter than the projectile (891), of equal mass (882) and heavier (4,998). These trials test the math and use synthetic controls only.

Run `python3 -IBS inverse.py` here. The [checker](inverse.py) uses rational square roots only for these exact controls. The formula above allows irrational roots.

[paper]: TWO_TARGETS.md
[paid]: catchers/incidence/BEARINGS.md
[lean]: TwoTargets.lean
[code]: two_targets.py
