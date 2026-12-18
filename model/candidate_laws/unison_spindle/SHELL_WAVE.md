# How long must the screen remember an impulse?

**2a · A finite transparent shell forgets too soon.** In the proposed
round geometry, a freely propagating pulse from the shell clears
it in at most one light crossing of the diameter. The observed
electric response lasts longer than the bounded response tested
here permits. An [incoming horizon reading](HORIZON.md) gives a
different prediction that the same reports support.

[Value and slope](boundary.py) · [Results](boundary.json) ·
[Retarded shell](shell_wave.py) · [Results](shell_wave.json) ·
[Duration bound](memory_range.py) · [Results](memory_range.json) ·
[Independent checks](test_boundary.py) · [Finite inequalities](Fringes.lean)

## What do the observers compare?

**1 · Repair and 2b · agreement.** Keep the eight [Spindle runs](manifest.json)
and the [electric and loop detectors](THERMAL.md). Verify both
receipts of each settled sphere. Count the common records once.
The receivers are 0 and 79 on L1 and 0 and 319 on L2. Use the
recorded opening differences, transfers and stop with zero feedback
from meter errors. In each of the three dipole and five quadrupole
components let $J_i$ be the projected transfer, $G_i$ the loop
reading, $O_i$ the opening average and $C_i$ the closing report.
Write bars for conditional means. In units of one aligned write,

$$
P_0=0,\quad I_i=J_i-hk\bar G_i,\quad P_i=P_{i-1}+I_i,
\qquad \bar C_i=P_i,\quad \bar O_i=P_{i-1}.
$$

Here $h=1/3$ and $k$ is the mesh frequency. The observed
$\hat I_i=J_i-hkG_i$ has error variance $\sigma^2=\alpha k^2/3$.
Each electric report has variance 3. The three sets of meter
errors are independent in this preparation. All tails below
use the calibrated Gaussian approximation. These archives have
been explored before. The controls share data.

## Can two meter readings be the value and slope of a wave?

The [retarded reconstruction theorem](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1943)
uses compatible value and normal derivative. Test that premise
before continuing to depth. In optical coordinates write

$$
ds^2=N^2(-dt^2+dx^2+S^2d\Omega^2),\quad
N=\operatorname{sech}(Kx),\qquad S=\sinh(Kx)/K .
$$

Use the continuous flat limit at $K=0$. Try $K=2\pi(\pi/6)/\log3$
from the [hand](CLOCK.md), zero and $10^{-4}$. The [round area](SHELL.md)
gives $S(b)=a=\sqrt{6\sqrt3 F/(16\pi)}$ for $F$ homes. Here $a$
is the areal radius divided by the shell's proper period. The
central optical period is one. These assignments include a redshift.

The reduced conformal scalar $f=SN\phi$ in harmonic $\ell$ satisfies
$f_{xx}-f_{tt}=\ell(\ell+1)f/S^2$. For $|t|<x$ put

$$
u=\frac{\cosh(Kx)-\cosh(Kt)}{K\sinh(Kx)},\qquad w=u^\ell .
$$

Set $w=0$ outside that interval. At zero curvature use
$u=(x^2-t^2)/(2x)$. Direct differentiation gives
$u_{xx}-u_{tt}=2u/S^2$ and $u_x^2-u_t^2=u^2/S^2$.
Thus $w$ satisfies the same wave equation. Its zero boundaries
are characteristic for $\ell=1,2$, so there is no distributional
source there. Integrate the difference of the equations times
the opposite solution over lag. Time derivatives cancel and
regularity at the origin sets the radial Wronskian to zero.
Consequently $\int w f_x=\int w_x f$ at $b$ at any time shift,
also for the time derivative of the field.

Try a boundary value $F_s=X/h$ whose piecewise linear interpolation
has derivative $P_i$ on interval $i$, and an outward derivative
$g hk\bar G$ interpolated between opening labels. The link drift
$X_i-X_{i-1}=h P_i$ motivates the first choice. The second is a
hypothesis. If $f=A F_s$, write $q=A'/A$. Try $q=0,S'/S,1/(a\cosh Kb)$
for the reduced, optical and physical fields. Integrate $w,w_x$
over each interval to obtain $W,R$. Let $V$ take the first
difference of the opening values followed by $W$. The measured
contrast is

$$
(R-q W) C -g V(hkG).
$$

It should vanish in mean. Disjoint windows leave one extra
opening for the last difference. The covariance follows directly
from the three meter variances. For an unknown coefficient minimize
the squared standardized residual over the allowed linear combinations
by a generalized eigenvalue. Its upper tail against the original
sample count is conservative since the true combination is among them.

| L2 comparison | Components | Unit gain, reduced field | Any gain, reduced field | Any gain and offset |
|---|---:|---:|---:|---:|
| Hand, dipole | 267 | $1.77\,10^{-19}$ | 0.0158 | 0.789 |
| Hand, quadrupole | 445 | $4.79\,10^{-21}$ | 0.0072 | 0.860 |
| Flat, dipole | 54 | $2.41\,10^{-61}$ | 0.000104 | 0.739 |
| Flat, quadrupole | 90 | $8.30\,10^{-27}$ | $7.68\,10^{-8}$ | 0.848 |

The unit assignment fails. The gain-only comparison at the hand
rate weakens with a quarter-period shift. The free fit is inconclusive
and can even suppress the slope term. The results include the other
normalizations, next-opening read and jumps at half labels.

## Can the measured impulse radiate back to the same shell?

Try a different construction. For the optical field use a
transparent sheet source with strength $2I_i$ per unit area, with
no subsequent reflection, incoming radiation or other source.
Opening data confined to the interior clear after diameter $2b$.
For an angular cosine $\mu$, optical distance $d$ satisfies
$\cosh Kd=1+(Ka)^2(1-\mu)$. In the spherical integral the derivative
$a^2|d\mu|=S(d)\,dd$ cancels the denominator in the retarded kernel
$\delta(t-d)/(4\pi S(d))$. Each impulse therefore gives the taps

$$
H_\ell(d)=P_\ell\left(1-2\left[\frac{\sinh(Kd/2)}{Ka}\right]^2\right)
\quad(0\le d\le 2b),
$$

with zero elsewhere and $d/(2a)$ in the flat limit inside the square.
Here $P_\ell$ is the Legendre polynomial. Sample at lag zero from
the right. Use the same late writes after $\lceil 2a\rceil$ in
each geometry and omit the last unpaired closing. Whiten
$C-H\hat I$ with covariance $3\,\mathrm{Id}+\sigma^2HH^\top$
for the retained convolution rows.

| L2 closings | Count | Hand shell | Flat shell | All earlier impulses, unit weight |
|---|---:|---:|---:|---:|
| Dipole | 870 | 1.544 | 1.483 | 1.031 |
| Quadrupole | 1,450 | 1.251 | 1.222 | 0.972 |

Entries are squared standardized residuals per component.
The shell upper tails are below $2\,10^{-8}$. Half-period
delays and next openings also disagree. The accumulated reading
has tails 0.256 and 0.771. Its prediction follows from repair.

## Does changing the radius suffice?

Keep the [local angular dispersion](THERMAL.md), speed at most
light and positive step with $p$ the kick times drift. The
[second loop calibration](SPACING.md) pooled over 648 L2 corners
allows a common free transfer phase and uses a likelihood ratio
of 40 against the nominal law. Including the grid error, retain
$p$ between 0.085648 and 0.131945 within the tested range
$[0,2/3]$. Keep $h=1/3$ in the force meter. For
$\theta_i=2\arcsin(k_i\sqrt p/2)$ one needs

$$
2b\le 2a\le 4/\sqrt{\theta_2^2-\theta_1^2}\le 18.967 .
$$

The difference increases with $p$ by the positive series for
squared arcsine. The allowed positive whole turns cannot decrease
it at positive speed squared. This leaves up to 19 causal taps for
any of these curvatures and regular subperiod sampling. Even at an
integer upper endpoint a tap exactly on the crossing would require
care. Here the upper bound is strictly below 19.

Allow **any common scalar taps** of magnitude at most one in the
first $m=19$ slots. Start at write 21 so the earliest impulse is
write 3, after the calibration. Use as weight $w_t$ the five-point
mean of next openings with reflected ends. Conditional on that
independent instrument and the calibration, form

$$
A=\sum_t w_t^\top C_t,\qquad
B_j=\sum_t\hat I_{t-j}w_t^\top,\qquad
E_j=\sigma^2\sum_t w_{t+j}w_t^\top
$$

with zero weights outside the tested interval. The smallest possible
projected residual is $A-\sum_j|\operatorname{tr}B_j|$.
An upper bound on its variance at any fixed true taps is

$$
3\sum_t\|w_t\|^2+m\operatorname{tr}E_0+
2\sum_{j=1}^{m-1}(m-j)|\operatorname{tr}E_j| .
$$

Expand the square of the filtered noise and bound each lag product by
one. For matrix contractions replace the absolute traces by sums of
singular values, leaving the diagonal variance term unchanged.
A positive lower residual divided by the upper standard deviation
bounds the true standardized discrepancy from below.

In **834** dipole components this gives **3.632** standard errors,
one-sided tail 0.000141 conditional on the calibration. Allowing
0.025 for calibration and 0.025 for the projection, the required
common amplitude bound is at least **1.284**, or a missing mean
response at unit gain needs RMS at least **0.216**. Swapping the
meters gives 3.557 standard errors. Allowing directional mixing
gives 2.424. Dropping L2-6093 gives only 1.827, the quadrupole
1.455. Free mixing separately on each run is inconclusive.

This excludes a class of passive short responses under the stated
calibration. A reflective field, a persistent boundary memory, a
different dispersion or a different readout remain possible. No
physical radius or spacetime dimension follows from the exclusion.
