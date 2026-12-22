# What the two windows require of a comoving chart

**2a · Delivered readings.** On L1 opening 202612914, observer 8 can
compare its loop 12 with other homes' delivered journals. The
[home-matched trials](REPEAT.md) at both finer thresholds give these
first changes. Time $t$ means origin loop write $t+1$, starting at
zero. It is separate from receipt time.

| Intervention | $U=72^\circ$ | $B=108^\circ$ | $C=\pi-\arctan(2)/2$ |
| --- | --- | --- | --- |
| Opening 43, either sign | 12 at 2 | 13 at 3 | 11 at 5 |
| Write two, contact 3 | 25 at 4 | | 3 at 7 |
| Write three, contact 2 | | 23 at 6 | |

**2b · Conditional reading.** Assume the same comoving round shell in
a 3+1 FLRW chart across the matched arms, synchronized proper periods
$T$, the supplied bearings and a simultaneous pulse from both source
endpoints. Use the nearer endpoint and direct shortest spatial
geodesics. Assume prompt, reliable first detection on arrival and one
isotropic propagation speed $0\le v(\tau)\le1$ in causal units. Thus
optical time advances by $v(\tau)d\tau/a(\tau)$ for proper time
$\tau$ and scale factor $a$. Silence bounds travel only under that
visibility assumption. The tested interventions belong to different
settlements. Their common calibration is a premise.

## Two windows, no fitted launch phases

Write $u,b,c$ for comoving distances at $U,B,C$, and $x,y,z$ for
optical times at $t=2,4,6$. The three release times $p,q,r$ in
optical coordinates must satisfy

$$
p+u\le x,\quad y<p+c,\qquad
q+u\le y,\quad z<q+c,\qquad
x\le r,\quad r+b\le z .
$$

The last pulse must launch no earlier than sample 2. This is an
event assignment. Each of $y-x,z-y$ is strictly less than $c-u$.
Their sum is at least $b$, so **$2u+b<2c$**.
[Composition.lean](Composition.lean) proves this implication in
`two_windows`. The weaker silence through 6 suffices on all six
[openings](REPEAT.md) at the two finer thresholds.

Let $s_\theta=\sin(\theta/2)$. By the spatial cosine rules the
distances on a fixed shell are proportional to $s_\theta$ for
$k=0$, or $2\operatorname{asinh}(\rho s_\theta)$ for $k=-1$.
The flat ratio $2(c-u)/b=0.9249573\ldots$ already fails. Negative
curvature decreases it. For $k=+1$ in unit curvature coordinates,

$$
D(\theta)=2\arcsin(\rho s_\theta),\qquad
\rho=\sin\chi,\qquad 0<\rho\le1 .
$$

Here $\chi$ is the shell's comoving radial angle. The ratio increases
strictly with $\rho$ and exceeds one at the equator. To see both
monotonicities, divide the integral of the distance derivative over
$[s_U,s_C]$ by its integral over $[0,s_B]$. For increasing $\rho$,
the ratio of new weight to old for $(1\mp\rho^2 s^2)^{-1/2}$ increases
with $s$ on the sphere and decreases on hyperbolic space. Its
weighted average on the first interval is higher in the increasing
case and lower in the decreasing case. Both endpoints shift right,
removing a lower tail and adding an upper one.

Bisection gives the necessary **$\rho>\rho_*$**, with
$0.58283759<\rho_*<0.58283760$. This does not select an expansion
history or even distinguish the two hemispheres.

## A conditional geometric consequence

For a comoving unit velocity $n$, the FLRW Einstein tensor gives
$G(n,n)=3[(\dot a/a)^2+1/a^2]$ for $k=+1$.
See [David Tong, General Relativity, equations 4.209 and
4.212](https://www.damtp.cam.ac.uk/user/tong/gr/grhtml/S4.html).
Only the geometric side enters. Over $N$ periods, let
$Q=\int d\tau/a$ be the available causal distance. Cauchy–Schwarz
gives $T^2\langle G(n,n)\rangle\ge 3(Q/N)^2$, with a proper-time
mean. On $[2,6]$, $Q\ge z-x\ge b>D_{\rho_*}(B)$, so

$$
T^2\langle G(n,n)\rangle_{2,6}>0.180825 .
$$

## Extra hypothesis for a single period

The [78 to 105 cascade](COMPOSE.md) on the same opening spans at
least $A=60^\circ$ between endpoint sets. **Only if** its input
follows sample 3 and its output is available by sample 4 at those
endpoints must $Q_{3,4}\ge D(A)$. Then

$$
T^2\langle G(n,n)\rangle_{3,4}>1.04933 .
$$

Opening 43 reaches $B$ by 3 while $C$ stays silent through 4. Hence
the loop channel's causal-distance-weighted speed obeys

$$
\bar v_{3,4}
=\frac{\int_{3T}^{4T} v\,d\tau/a}{Q_{3,4}}
<\frac{c-b}{D(A)}
\le\frac{C-B}{A}=0.6713754\ldots<0.672 .
$$

The same integral comparison on $[s_B,s_C]$ and $[0,s_A]$ puts
the maximum at $\rho=1$. See `speed` in [Composition.lean](Composition.lean).
The [law](../../law.py) samples the inherited loop before applying
the current gain to transport. A fifth-write close may be available
only after the fifth loop sample. Moving the deadline to the sixth
sample removes both one-period inferences. A slower loop channel
also allows a faster causal channel.

These are necessary inequalities within a supplied chart. Delays,
[noncomoving motion](MOVING.md) and incidence propagation change the
inference. No physical gravity, stress source, clock synchronization
or universal coupling has been measured here.

[Calculation](bounds.py) · [Tests](test_bounds.py) ·
[Window data](repeat.json) · [Cascade data](compose.json)

~~~sh
python -B -m model.candidate_laws.unison_latch.light.windows.bounds
python -B -m pytest -q model/candidate_laws/unison_latch/light/windows/test_bounds.py
~~~
