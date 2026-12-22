# How much kinetic energy does a failed return imply?

**2a · Observer measurement.** For one link and one write, take the
[calibrated return experiment](PLAN.md) with a retained reference at
both ends. In temporal gauge the return acts by
$U_{\rm new}^\dagger U_{\rm old}=\exp(-hE)$ on the travelling half.
A frame change conjugates the round trip if the temporal references
transform with it. For a block of size $d$ let $\theta_j$ be the real
eigenvalues of $-ihE$ in the actual drift, before reducing modulo
$2\pi$. Write $\Delta=\max\theta-\min\theta$. With the
[Loom action](../../unison_loom/ACTION.md#work-and-stability) and $h=1/3$,

$$
p=1-\left|d^{-1}\sum_j e^{i\theta_j}\right|^2
 = \frac{2}{d^2}\sum_{j<k}(1-\cos(\theta_j-\theta_k)),
\qquad
S=\sum_{j<k}(\theta_j-\theta_k)^2
 = d\sum_j(\theta_j-\bar\theta)^2,\qquad
K_d=\frac{S}{10dh^2}.
$$

Here $p$ is the probability of rejecting the prepared pair. The
recorded count estimates $p$. These comparisons lose the phase
common to each block, so $K_d$ counts only noncentral kinetic energy.
A single reading also loses winding. For example $(-2\pi,0,2\pi)$
and $(0,0,0)$ give the same certain return.

## Sharp inverses

For $d=2$, $S\ge 4\arcsin^2\sqrt p$, with equality if
$\Delta\le\pi$. For $d=3$,

$$
6\arccos^2\!\left(\frac{3\sqrt{1-p}-1}{2}\right)
\le S, \qquad
S\le 8\arcsin^2\!\sqrt{9p/8}\quad\text{if }\Delta\le\pi.
$$

The lower bounds allow any winding. On the stated upper branch the
qutrit has $p\le8/9$. After removing the midpoint of the extreme phases
its trace is $2\cos(\Delta/2)+e^{i\beta}$ with
$|\beta|\le\Delta/2\le\pi/2$, of modulus at least one. For stable
evaluation the left side equals
$24\arcsin^2\!\sqrt{3p/(4(1+\sqrt{1-p}))}$.

**Proof for three phases.** If the adjacent ordered gaps are $x,y$,
the squared gaps $z_i=x^2,y^2,(x+y)^2$ sum to $S$ and their pairwise
products sum to $S^2/4$. Thus the $z_i$ are the roots of
$z(z-S/2)^2-r=0$ with $r=\prod_i z_i$. For $S>0$ all three roots are
nonnegative exactly on $0\le r\le S^3/54$, by the turning points at
$S/6,S/2$. At the endpoints they are respectively $(0,S/2,S/2)$
and $(S/6,S/6,2S/3)$. Throughout, $z_i\le2S/3$.

Set $f(z)=1-\cos\sqrt z$. On distinct roots implicit differentiation gives

$$
\frac{d}{dr}\sum_i f(z_i)
 =\sum_i\frac{f'(z_i)}{\prod_{j\ne i}(z_i-z_j)}
 = \frac{[f'(z_3)-f'(z_2)]/(z_3-z_2)-[f'(z_2)-f'(z_1)]/(z_2-z_1)}
 {z_3-z_1}
$$

for increasing $z_i$. This is nonnegative when $f'$ is convex.
For $u=\sqrt z$,

$$
f'''(z)=\frac{(3-u^2)\sin u-3u\cos u}{8u^5},\qquad f'''(0)=1/120.
$$

The numerator starts at zero and has derivative
$u(\sin u-u\cos u)\ge0$ up to $\pi$, since the inner derivative
is $u\sin u$. Both numerator terms are nonnegative between $\pi$
and $4\pi/3$. This covers $0\le S\le8\pi^2/3$. Evaluating at
the two endpoints by continuity, including $S=0$, gives

$$
\frac89\sin^2\!\sqrt{S/8}
\le p\le
1-\left(\frac{1+2\cos\sqrt{S/6}}{3}\right)^2.
$$

The right side increases to one on that interval. Its inverse gives
the lower bound even for larger $S$, which already exceeds the
maximum inverse value. The left side increases on $S\le2\pi^2$,
guaranteed by $x+y\le\pi$. Equal gaps attain the lower inverse,
and coincident phases attain the upper inverse on the allowed branch.

## From intervals to contrasts

Along either extremal shape the gaps have magnitudes $c_i\sqrt S$
with $\sum_i c_i^2=1$. Consequently
$d^2\,dp/dS=\sum_i c_i^2\,\mathrm{sinc}(c_i\sqrt S)\le1$,
where $\mathrm{sinc}(u)=\sin(u)/u$ with value one at zero. Thus
the remainder $S-d^2p$ increases weakly along each inverse. Its
extrema on a probability interval use the lower inverse at the low
end and the upper inverse at the high end, intersected with the
admissible domain. This permits a pooled linear estimate of
$d p/(10h^2)$ plus simultaneous bounds on the remainder divided by
$10dh^2$. The same argument works for two levels.

**Branch check.** [Bound.lean](Bound.lean) gives a coarser energy
sandwich and the temporal guard. The trace modulus is at most
$d-2+2|\cos(\Delta/2)|$ by summing the extreme pair first. If
$d\sqrt{1-p_{\rm upper}}>d-2+J/2$ then $|\Delta-\pi|>J/2$.
The opening spread is zero. In the [link update](../../unison_loom/connection.py)
the load term and trace subtraction are scalar on each block. Each
incident loop contributes a skew part of a unitary of operator norm
at most one times $6/m$ for circuit length $m$. The change in
spread is at most $2h^2\sum_{\rm incident}6/m\le 8/15=J$ by
the extreme eigenvalue bounds, with two circuits of length at least
five. So an unbroken series of guarded writes excludes a crossing
of $\pi$. A failed guard leaves the lower inverse available. The
sharp qutrit argument above is analytic and checked numerically in
[test_inversion.py](test_inversion.py). The Lean file proves the
stated coarser inequalities and guard separately.
