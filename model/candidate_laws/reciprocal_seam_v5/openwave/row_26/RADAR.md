# Can one clock see the inverse-square contribution?

**2b · Conditional result for OW-26, 27 and 28.** One stationary observer
can isolate the sign of an inverse-radius term in the clock law of a
static spherical exterior. Track a freely moving mirror along one
radial line by marking each transmission and its immediate echo.
No clock on the mirror, bearing, source tag, initial speed, radius
or shared time zero enters the sign calculation. Four samples of a
quantity reconstructed from the echo history suffice. Four isolated
return times would be insufficient. A [shorter test](RADAR_RANGE.md)
retains two range increments and needs only three speed estimates
from the first 64 intervals.

**2a · What is missing on the release.** On [World fork 204](RAY_TRANSPORT.md),
U and T can [match a launch](SHORT_CLOCK.md). A [link clock](../row_27/visit_phase.md)
counts active visits. Neither comparison identifies a continuously
tracked, freely moving reflector, light and a static observer's proper
intervals on this release. The numerical checks below are **synthetic**.
A [transverse mark](#what-the-clock-cannot-settle) can test an assumption
that radial echoes alone leave entirely open.

[Plan](RADAR_PLAN.md) · [Finite proof](Radar.lean) ·
[Calculation](radar.py) · [Clock records](radar.json) · [Checks](test_radar.py)

## From a pair of marks to a sign

Take light speed one. Let A use its own clock to assign
$T=(\tau_++\tau_-)/2$ and $\rho=(\tau_+-\tau_-)/2$
to the reflection, using the return and send readings. Assume an
outgoing timelike mirror, radial null signals, negligible reflection
delay, matched marks and negligible recoil. For the **differential**
ratio $D=d\tau_+/d\tau_-$,
$$
 v=d\rho/dT=(D-1)/(D+1),\qquad p=1-v^2=4D/(1+D)^2 .
$$
This follows by differentiating A's assignments. The corresponding
frequency shift uses the reciprocal of the interval ratio. Compare
[Carrera and Giulini, Eq. 13](https://arxiv.org/pdf/gr-qc/0605078#page=4)
for reflection in a local frame.

Assume the radial line element $-F(r)dt^2+dr^2/F(r)$ where $r$ is
the areal radius and $F>0$. A stays at the launch sphere $r_0$,
$N_0=\sqrt{F(r_0)}$. Null travel gives $dT=N_0\,dt$ and
$d\rho=N_0\,dr/F$. The radial free-particle action per unit test mass
in A's coordinates is
$$
 -\int \frac{\sqrt F}{N_0}\sqrt{1-v^2}\,dT.
$$
Its time translation integral gives $E=\sqrt{F/p}$ constant. This
action assumes free metric motion. Deriving such motion from the
[release action](../action/README.md) remains a separate premise.

Compute $s=\int_0^\rho p\,d\rho$ from A's record. The first integral
gives $s=N_0(r-r_0)/E^2$. Write $k=E^2/N_0$, $c=r_0/k>0$. Thus
$r=k(s+c)$. For the test family $F=1-2m/r-L r^2-2h r$,
$$
 p(s)=A-B/(s+c)-C(s+c)^2-H(s+c),\qquad
 (A,B,C,H)=E^{-2}(1,2m/k,L k^2,2hk).
$$

Form ordinary divided differences by subtracting consecutive values
and dividing by the span of their outermost arguments at each step.
[Lean](Radar.lean) proves `radarFactor`, `thirdProfile`, `massSign`
and `recoverOffset`. At four distinct increasing arguments,
$$
 d=p[s_0,s_1,s_2,s_3]=B/\prod_{i=0}^3(s_i+c).
$$
The sign is exactly the sign of $m$. This eliminates both the uniform
term and the linear control that the [three bearings](OPTICAL_RAY.md)
alone miss. An extra inverse power or a general radial profile is
outside the result. With a fifth argument let $e=p[s_1,s_2,s_3,s_4]$.
If $B\ne0$, then $c=(e s_4-d s_0)/(d-e)$. Recover $B$ from $d$, then
the quadratic from three values. The dimensionless estimates are
$m/r_0=B/(2Ac)$, $Lr_0^2=C c^2/A$, $h r_0=H c/(2A)$. A vanishing
compact contribution gives no offset by this method.

In this family the proper-time radial geodesic equation gives
$d^2r/d\tau^2=-F'/2=-m/r^2+Lr+h$. Hence a positive sign means an
inward inverse-square **contribution**, even when the total acceleration
is outward. Testing the strength requires an independent source
prediction $m=G_N E_{\rm source}/c_{\rm light}^4$ in physical units.
The mirror integral $E$ is unrelated to that source calibration.

## What survives finite timing?

Set $r_0=1$, $E^2=1.6$ for generating the controls. Neither value
is supplied to the estimator. Start the clock at release, use
$T_i=i/64$, and store each increment of $\rho$ in ticks of
$\delta=2^{-38}$. Starting from zero, the cumulative sum and
$T_i$ give both recorded marks. Use knots every 32 intervals.
The first four knots use the launch plus 96 pairs of marks.
The first five use 128 pairs. At the last knot $T=2.5$ compare
the range with the forecast obtained by integrating
$ds/dT=p\sqrt{1-p}$ and $d\rho/dT=\sqrt{1-p}$ from launch.
The last 32 intervals are wholly withheld.

| Synthetic inputs $(m,L,h)$ | Interval enclosing $d$ | Sixth range error, absolute |
|---|---:|---:|
| Flat, uniform or linear control, $m=0$ | Each includes zero | Offset undetermined |
| $(.08,0,0)$ | [.11839, .13091] | .00000323 or less |
| $(.08,.01,.02)$ | [.13082, .14488] | .00000370 or less |
| $(-.02,.01,.02)$ | [−.03171, −.01997] | .00000042 or less |

Only the sign uses certified intervals. The forecasts and recovered
coefficients are numerical point estimates. The [independent check](test_radar.py)
integrates in radius and inverts for every knot and intermediate pair.
Increasing the allowed timing error to $2^{-20}$ makes the last
sign inconclusive.

Allow one tick of error in each recorded time. The true midpoint
can shift by $\delta$, so the range error at the nominal midpoint
is at most $2\delta$ using $|v|<1$. Let $\Delta=1/64$, $|v'|\le l=.11$
and $|v''|\le j=.18$ in radar time. These bounds need independent
support in a physical use.

* At launch use a three-point forward derivative, elsewhere a
  three-point backward derivative. The quadratic interpolation
  remainder and the sum of the absolute coefficients give speed
  error $u=j\Delta^2/3+8\delta/\Delta$ and $p$ error $u(2+u)$.
* Within a step estimate $\int(v-v^3)dT$ by its duration times
  $g(\bar v)=\bar v-\bar v^3$ at the measured mean velocity. The
  exact variance is at most $l^2\Delta^2/4$ by the range bound.
  With $|g''|\le6$, $|g'|\le2$ on the admitted speed interval, the
  step error is at most $3l^2\Delta^3/4+8\delta$. Sum these errors
  and use rational interval arithmetic for all divided differences.

For the chosen inputs $1\le r\le4$ gives $.52\le F\le1.04$,
$F_0\ge.79$, $|F'|\le.28$, $|F''|\le.34$, with primes on $F$
denoting radial derivatives. The trajectory stays inside by
$r\le1+2.5(1.04)/\sqrt{.79}<4$. Differentiating
$dr/dT=vF/N_0$ gives
$$
 v'=-FF'/(2E^2N_0),\qquad
 v''=-vF((F')^2+FF'')/(2E^2 F_0).
$$
These imply the stated smoothness bounds.

## What the clock cannot settle

A powered mirror in flat spacetime can follow the same $\rho(T)$.
Even if free travel is secured, replacing the angular radius alone
preserves **all** radial echoes and radial geodesics. For example,
keep $F=1-.04r$ in the radial metric, start at $r=1$ and assign
spherical area $4\pi R^2$ with $r=3R/4+1/(4R)$, $R\ge1$.
Then $F=1-.03R-.01/R$. The time component now appears to carry
a compact term. The radial coefficient in $R$ has the extra factor
$(dr/dR)^2$. The inverse-square conclusion would be unjustified.

Put a stable small transverse mark on the mirror. Measure its angular
width at matched returns. Here is why that extra comparison helps.
In a general static radar chart write
$$
 ds_{\rm metric}^2=N(\rho)^2(-dT^2+d\rho^2)+R(\rho)^2d\Omega^2,
 \qquad N(0)=1.
$$
Free radial travel gives $N^2=\mathcal E^2 p$ where
$\mathcal E=E/N_0$ in the earlier metric. For a radial pencil with
small angular momentum per unit energy $b$, the central angle changes
at rate $d\phi/d\rho=bN^2/R^2$ to first order. The emission angle is
$b/R(0)$ to that order. The angular diameter distance is therefore
$$
 D_A(s)=\mathcal E^2 R(0)R(s)\int_0^s\frac{du}{R(u)^2},\qquad
 D_A''(s)=\frac{R''(s)}{R(s)}D_A(s).
$$
Before caustics, with $R>0$, a linear inverse angular width throughout
a band is equivalent to an affine $R(s)$ there. For increasing $R$
this is exactly the missing reciprocal radial form up to a constant
rescaling of static time. An unknown fixed mark size and one gain
cancel. A finite set of comparisons alone cannot exclude an arbitrary
warp between samples.

For the explicit pair above, $N_0D_A=r-1$ originally. The alternative
gives
$$
 N_0D_A=R\left[\tfrac34(1-1/R)-\tfrac1{12}(1-1/R^3)\right].
$$
[Lean](RadarWidth.lean) proves that the gap is $(R-1)^3/(12R^2)$
and the ratio strictly decreases. Fixing the gain at one event
cannot fit a later event. The required mark and pencil are extra
apparatus. The [occupied mirrors](../row_27/occupied_mirrors.md)
in the reconstruction are monitored homes. Their first returns on
the sender's visit count lack this moving transverse mark and the
free radial proper-time calibration.

~~~sh
q=model.candidate_laws.reciprocal_seam_v5.openwave.row_26
.venv/bin/python -B -m "$q.radar"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$q.test_radar"
~~~
