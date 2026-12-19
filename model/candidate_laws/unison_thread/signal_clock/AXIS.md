# What changes when the central clock is calibrated only at its ticks?

**2a · 2b.** On [L3-1663001](../clock_past/fresh/README.md), keep one proper
unit per active interval for both receivers. The [six comparisons](../clock_past/fresh/CLOCK.md)
alone allow a non-flat metric with a geodesic central clock and dominant
energy. It reproduces both directions of **all 1,772 pairs** between the
443 closes of A (0) and closes 15, 16, 109, 110 of B (1279).
A separate weak-energy metric reproduces all 1,329 pairs for B at 67–69.
Each example fails a comparison outside its subset.

These are retrospective counterexamples to dropping a clock assumption.
The [reader](axis.py) checks reciprocal contacts from the original matched
delivery. Contact paths represent opportunities. Treating absent paths as
spacelike, common tick units and the metrics below are hypotheses. No signal,
stress or curvature measurement follows from [these checks](axis.json).

## A bound using only central proper times for the brackets

Take one causally convex chart $g=F^{-2}(-dt^2+d\mathbf x^2)$, $F>0$.
A is geodesic at the origin, so $\nabla_{\mathbf x} F(t,0)=0$.
Let $f(t)=F(t,0)$ and $P'=1/f$, with $P(t(A_i))=i$.
For points of B put $u=t-r$, $v=t+r$, $r=|\mathbf x|$ and
$U=P(u)$, $V=P(v)$. Require the respective axis events and direct
null rays in the chart. Then $A_i$ can reach B iff $i\le U$ and B
can reach $A_i$ iff $V\le i$. No clock synchronization is required.

Dropping angular motion and applying Cauchy–Schwarz along any future timelike leg gives

$$
 d\tau^2\le W^2 dU\,dV,\qquad
 W^2=\frac{f(u)f(v)}{F(t,\mathbf x)^2},\qquad
 (\Delta\tau)^2\le (\sup W)^2\Delta U\,\Delta V.
$$

Null convergence implies convexity of $F$ along straight null lines
by $\mathrm{Ric}(N,N)=2F''_N/F$ in 3+1 dimensions. Thus
$F\ge f(u)+r f'(u)$. **Concavity of the central $f$ suffices**
to recover the previous bound, since this tangent exceeds or equals
$f(t)\ge(f(u)+f(v))/2$. The resulting $W\le1$ holds even for varying lapse. Unit ticks alone leave concavity open.

The repeated brackets $58\le U<59$ and $78<V\le79$ at B 67 and 69
require $\sup W>2$. For the six comparisons take $w=\max(1,\sup W)$
on B 15–110, $c=1/w^2$, $X=93-c/2$, $Y=94-c/2$. The four positive
paths require $U_{15}\ge6$, $U_{16}=8+x$, $V_{109}=119-y$,
$V_{110}\le121$ with $x,y\ge0$. Keeping the two absences spacelike
and fitting both unit end legs gives

$$
 V_{16}>25+c/(2+x),\qquad U_{109}<101-c/(2+y).
$$

Using $c/(2+z)\ge c/2-z/4$ gives
$\Delta U<X-x+y/4$ and $\Delta V<Y-y+x/4$ on the middle leg.
Hence $Y\Delta U+X\Delta V<2XY$ and $93^2c\le\Delta U\Delta V<XY$.
This requires $34968w^4-34970w^2+1>0$, so
**$\sup W>1.000014299094$**. An independent upper bound on $W$ along B could therefore test the interpretation. For a calibrated radial traveller, $W$ is the proper interval divided by the geometric mean of the corresponding infinitesimal emission and reception intervals on A. Contact slots alone do not supply this calibration.

## Two explicit clocks in homogeneous metrics

Set $F(t,\mathbf x)=\sqrt{1+k^2t^2}$ and
$P(t)=\operatorname{asinh}(kt)/k-D$. All fixed positions are geodesic.
In orthonormal components with $8\pi G=1$ and no separate cosmological
term the Einstein tensor has energy density $\rho=3F'^2$ and isotropic
pressure $p=2FF''-3F'^2$. Since $FF''=k^2/F^2>0$, null convergence
and weak energy hold. Dominant energy holds iff $3k^2t^2\ge1$.

**Four closes.** Take $k=0.0017$, $D=325$, $P(t)>-1$, all of space.
Then $kt>\sinh(324k)>1/\sqrt3$. The past cutoff is spacelike.
All relevant rays lie inside this chart, with no reflecting boundary.
Join these radar values linearly, $e=10^{-7}$.

| B | 15 | 16 | 109 | 110 |
|---|---:|---:|---:|---:|
| $U$ | $6+e$ | $8+e$ | $100.5$ | $101-e$ |
| $V$ | $25+e$ | $25.5$ | $119-e$ | $121-e$ |

For $a=k(D+(U+V)/2)$, $b=k(V-U)/2$,

$$
 kt=\sinh a\cosh b,\qquad W^2=1+
 \frac{\sinh^2 b\,(1-\sinh^2 a)}{1+k^2t^2}.
$$

Every leg has $b>0.014$ and $\sinh^2 a\le k^2t^2\le\sinh^2(446k)<0.7$.
Thus $W^2>1.00003$. Each radial duration $L$ is strictly longer than
the required $n=1,93,1$, respectively, since $1.00003\Delta U\Delta V>n^2$.
In a plane set $r\dot\theta=\sqrt{1-(n/L)^2}\sqrt{\dot u\dot v}$
along that leg. This reduces the duration exactly to $n$, preserving
every comparison to A. This construction allows corners in B's path.
Insert unit proper ticks along B and continue at fixed positions at
both ends. There is room for all 443 closes since $P(t_{15})\ge15.5$
by convexity of $\sinh$ on positive arguments, and future proper time
is unbounded. The same metric fails the repeated brackets for any
B motion since they force $W\le\cosh(21k/2)<2$ throughout that leg.

**Repeated brackets.** Separately take $k=0.2$, $D=-68.5$, all real $t$
and all space. B stays at $kr=\sinh 2$ with $P(t(B_j))=j+0.5$.
Both geodesic clocks have 443 unit-spaced closes. At B 67–69,
$kt=-\sinh k,0,\sinh k$. Since

$$
 \sinh(1.9)<\sinh(2)-\sinh(k)<\sinh(2)+\sinh(k)<\sinh(2.1),
$$

all three closes have $58<U<59$ and $78<V<79$. Dominant energy
fails near $t=0$. This continuation makes B 15 able to reach A 25.
Neither chart reconstructs the entire delivery or identifies a source.

[Exact rational checks](axis.py) bound each hyperbolic sine by six
series terms and a geometric remainder. Replay from the repository root.

```sh
python -m model.candidate_laws.unison_thread.signal_clock.axis
python -m pytest -q model/candidate_laws/unison_thread/signal_clock/test_axis.py
```
