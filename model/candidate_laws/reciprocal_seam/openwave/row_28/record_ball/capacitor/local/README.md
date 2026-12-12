# Curvature from two local clocks and a capacitor

The [two-loop experiment](../beam/README.md) tests the angle assignment under the spherical law for the squared sines. Five settings rule out the six detector pairs tested.

[Nine oblique flights](FLIGHT.md) with the radial one can replace the outer clock, the work calibration and the arrival bearing. [One measured bearing](OBLIQUE.md) reduces that sufficient number to five. The [two electric responses](../echo/direction/README.md) can be distinguished on the same preparation. A physical launch angle remains open.

**A receiver at the centre is unnecessary.** On a static spherical
vacuum with a regular centre, the two electrodes can infer Λ from
their own elapsed times and the charging work. With unknown mass
inside the inner electrode, one extra comparison of light directions
suffices. At the [two-comparison return](../echo/README.md), two
candidate geometries with exactly the same timing and work predict
arrival angles of **1.04° and 9.09°** for a 10° launch.

[Calculation](read.py) · [Numerical predictions and source digests](record.json) · [Independent checks](test_local.py)

## What to measure

Use the spherical [test capacitor and reversible work protocol](../README.md#the-comparison).
Require a stationary four-dimensional Einstein vacuum annulus
with the [Kottler metric](../../../dynamic_trace/contrast/README.md)
in light units, $F>0$ throughout,

$$
 ds^2=-F(r)dt^2+dr^2/F(r)+r^2dΩ^2,\qquad
 F(r)=1-2M/r-Λr^2/3 .
$$

The subtracted blank, supports, test-field limit and common stress
convention matter. The uncharged geometry governs both comparisons.
The unknown radii are $a<b$. Each station times half a prompt radial
round trip from its own end, removing relay dwell. The results
$T_a,T_b$ require comparable proper clocks, with no synchronization.
Alternatively use the ratio of received to emitted periods on a
stationary one-way path from a to b. Let $W_a$ denote the electric
work referred to a, $γ=Q^2/(8π)$ for calibrated charge $Q$ with
$\hbar=c=1$, and $f=F(a)$. The [radial work integral](../README.md#why-the-upper-bound-suffices)
uses $q=U=\sqrt F$ in the displayed time coordinate. In local units

$$
 T_a=\sqrt f\int_a^b\frac{dr}{F(r)},\qquad
 W_a=\frac{γ}{\sqrt f}(1/a-1/b),\qquad
 z=\frac{T_b}{T_a}=\sqrt{\frac{F(b)}{f}}.
$$

Time and energy transform reciprocally. Thus $W_b=W_a/z$ and
**the phase $2W_a T_a=2W_b T_b$ cannot measure z**, even at perfect
precision. One phase and independently compared clocks suffice. Set

$$
 λ=b/a,\quad k=Λa^2/3,\quad μ=2M/a,\qquad
 P=\frac{W_aT_a}{γ}=(1-1/λ)\int_1^λ\frac{dx}{1-μ/x-kx^2}.
$$

## When the vacuum extends to a regular centre

Regularity excludes the mass term. Solving the clock equation gives
$k=(1-z^2)/(λ^2-z^2)$ and $f=(λ^2-1)/(λ^2-z^2)$. The domain
is $λ>\max(1,z)$. Redshift $z<1$ gives positive curvature,
$z>1$ negative curvature. The latter uses a static anti-de Sitter
patch with finite stations and the direct radial path.

For $z\ne1$ put $u=\sqrt{|k|}$ and
$v=\sqrt{|1-z^2|(λ^2-z^2)}/(λ+z^2)$. Integrating and using the
difference identity for inverse hyperbolic tangent or arctangent gives

$$
 P=\frac{1-1/λ}{u}
 \begin{cases}
 \operatorname{atanh}v & z<1,\\
 \arctan v & z>1.
 \end{cases}
$$

Indeed $v=u(λ-1)/(1-kλ)$. For positive curvature $λu<1$.
For negative curvature both arctangents before subtraction lie
between zero and $π/2$. No branch choice is left. For fixed z,
$1/u$ and $1-1/λ$ increase, and
$\partial_λ\log v=z^2(λ+1)/[(λ^2-z^2)(λ+z^2)]>0$.
The product grows continuously from zero to infinity. Thus a single
positive $P$ determines $λ$ uniquely.

For **equal clocks** $z=1$, the regular vacuum is flat. Exactly

$$
 P=(λ-1)^2/λ,\qquad
 λ=1+\tfrac12(P+\sqrt{P^2+4P}),\qquad
 a=T_a/(λ-1),\quad b=a+T_a .
$$

## Unknown interior mass

Take a direct oblique null ray from the inner to the outer electrode,
with local launch and incidence angles $α,β$ to the outward radial
direction. Both lie strictly between zero and $π/2$. The conserved
angular momentum per Killing energy is $r\sin α/\sqrt{F(r)}$ at
launch and the analogous quantity at reception. Consequently
$λ=z\sin α/\sin β$. Require $λ>1$ and identify the same ray.
The outer electrode must cover the arrival point and transfer the
angle calibration to that point. Its lapse is constant on the shell.

With $x=r/a$ and $w=(x^3-1)/(λ^3-1)$, eliminating $μ,k$ gives

$$
 xF(ax)=x-(1-w+wλ)+f(1-w+wλ z^2).
$$

The first difference is strictly positive inside the interval by
concavity of the cube root and zero at the endpoints. The coefficient
of $f$ is strictly positive. Thus the integral for $P$ decreases
strictly with $f>0$. It tends to zero at infinity. As $f$ tends to
zero the integrand grows to one with a nonintegrable endpoint
singularity, since the smooth first difference vanishes at least
linearly. Every positive $P$ determines one $f$. Recover

$$
 k=\frac{λ-1-f(λ z^2-1)}{λ^3-1},\quad μ=1-f-k,\qquad
 a=\frac{γ(1-1/λ)}{W_a\sqrt f},\quad Λ=3k/a^2,\quad M=μa/2 .
$$

This also covers $z=1$ with mass present. Reject a disallowed mass or
any inferred geometry in which the ray would turn. For an outward
crossing the radial null equation requires

$$
 \sin^2 α\,\max_{1\le x\leλ}\frac{F(ax)}{x^2}< f .
$$

Differentiation puts the maximum at $3μ/2$ clipped to the interval.
The solution fixes Λ in physical units only with a calibrated work
or elapsed time and the stated source identification.

## What the short Level 202 records distinguish

In release `20261203-electric-seams-v1` the [charging circuit](../cuts/README.md)
at faces 77348–77458 gives $W=1/12$ on the catalogue reference.
For the [sharp challenge](../echo/record.json) from 1360241572
to the relay at 1360241240 the reply and blocked control first differ
at free comparison two, by $1/9$ at the sender. The coherent relay
adds one dwell comparison. The [phase comparison](../tick/README.md)
gives the isolated work-step product $ω=1/36$. Its underlying
rotations use the preloaded and original copies. These are simulated
follow-ups at archived addresses. The [receipt](record.json)
records the shared run manifest and input digests.

As a **conditional test**, assign a local round trip of $n/3$ to
$n$ free comparisons, $W_a=1/12$, and $γ=1/(2\cdot137.036)$.
Use the two [mode labels](../../catalogue/README.md#a-circle-the-three-measurements-do-establish)
to propose $z=\sqrt{29/30}$. The second label comes from another
support. No clock comparison assigns it to this relay.

* Assigning **both absolute labels** on the regular positive branch
  gives $λ=\sqrt{7/6}$ and $P=0.0072522615434$. This requires only
  $0.00190520$ comparisons for a full return. The two-step reading
  gives $P=2ω/(2γ)=7.61311111$ under those unit choices.
* Keep just the proposed **ratio** z. The regular solution now
  predicts a different $λ$. Allowing a mass instead can retain
  $λ=\sqrt{7/6}$ as an additional proposed **radius ratio**.
  The latter fit uses no absolute lapse labels. It predicts
  $2M/a=0.691903$ at two comparisons.

| Round-trip count | Regular $λ$ | Regular $ΛT_a^2$ | Mass allowed at fixed $λ$, $ΛT_a^2$ | Arrival at 10°, regular / mass allowed |
|---:|---:|---:|---:|---:|
| 1 | 5.574 | 0.071407 | 1.78405 | 1.755° / 9.095° |
| **2** | **9.411** | **0.082809** | **1.17722** | **1.040° / 9.095°** |
| 4 | 16.986 | 0.091020 | 0.11683 | 0.576° / turns before reaching b |

The first and last rows are timing controls on separate hypothetical
ranges. Only the middle uses the measured free count. **The timing,
work and z cannot distinguish the two middle-row solutions.** With
launch angles between 8° and 12°, the regular prediction is below
2.35° and the other above 7.27°. Even ±2° reception errors leave
disjoint intervals for these fixed inputs. The [tests](test_local.py)
bound the second solution's $f$ with rational upper and lower sums
on 256 subintervals. They check that these launches cross at counts
one and two and turn at four. No such angular measurement was made.

### Even if the clocks agree

The [two local phases](../echo/reference/README.md) compare the
product of energy and duration at each end. Rescale the local
duration at the relay by c and its energy by 1/c. Every measured
phase is unchanged. This is a freedom of physical interpretation
of a given record. The law and its field update stay fixed.

Grant identical proper units and matched counts anyway. Put z = 1
in the same two-count control. At equal rates the equation
F(a) = F(b) reduces to 2M/a = λ(λ+1)Λa²/3. The regular solution
has Λ = 0, λ = 9.50794. The other solution at λ = √(7/6)
has 2M/a = 0.69192 and ΛTₐ² = 1.15704. A 10° launch would
arrive at 1.046° or 9.251°. Both satisfy the measured action and
count with the same charge convention. Deciding between them needs
an additional observation or an independent regularity theorem.

**Is the redshift itself resolved?** At count two its predicted
difference from equal local durations is 0.033616 of a comparison.
Whole counts alone cannot resolve this by rounding. With separate
identical proper frequency standards gated to those arrivals,
a raw standard rotation of $2/27$ per comparison would give a
difference of 0.0024901 radians. The [existing detector forecast](../tick/read.py)
uses contrast at least 0.879589409. For two copies of its 32-bank
design allow 64 probability estimates, $N$ independent trials each.
Hoeffding and a union bound give simultaneous 99% rotation errors
at most

$$
 2\arcsin\!\left[\frac{8\sqrt2}{0.879589409}
 \sqrt{\frac{\log 12800}{2N}}\right].
$$

At $2^{24}$ trials the bound is 0.01366 radians per rotation and
does not resolve the difference. At the separate catalogue budget
of $2^{38}$ per setting it is 0.000107, sufficient even allowing
both rotations to vary under both predictions. This is a sensitivity
calculation for independent standards. The same capacitor phase
compared at both ends cancels the redshift exactly. The qualified
clock pair, radial light assignment and spherical Maxwell conversion
remain open.

## Replay

From the research repository root run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/capacitor/local
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.capacitor.local.read | diff - "$d/record.json"
python3 -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true "$d"
~~~
