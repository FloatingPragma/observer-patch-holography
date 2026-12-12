# Two clock ratios can replace the radius survey

The [local comparison](../local/README.md) replaces the central clock by two electrode clocks and a bearing. The [four-interval test](../front/PROOF.md) needs only one proper clock on a plate.

**One central echo and one charging work suffice with two stationary
clock ratios and a bound on the lapse profile.** The bound follows
from radial null saturation and angular null convergence. Substituting
a second echo for the inner clock can give a false positive even on
that branch.

## Two clocks compared with the centre

Use the regular static spherical metric, central work $W$ and charge
calibration $\gamma$ of the [capacitor comparison](../README.md).
Call the unknown areal radii $0<r_a<r_b$. Observer 0 compares the
shell clocks with its own by stationary signals, obtaining
$0<q_b<q_a<1$. Let $s_b$ be half the prompt radial echo **from
the centre** to the outer station and back, in central light units.
Set

$$
 x_i=\sqrt{1-q_i^2},\quad u_i=\operatorname{atanh}x_i,\quad
 K=u_b/s_b,\qquad H=1/x_a-1/x_b .
$$

Here $K$ is an inverse length. Require throughout the ball

$$
 g=q/U\ge1,\qquad
 \frac{1-q(r)^2}{r^2}\ge\frac{x_b^2}{r_b^2}\quad(0<r\le r_b).
$$

For example, use the [null Ricci identities](../../../vacuum_identity/README.md#boundary-identity)
with radial contraction zero and angular contraction nonnegative.
Then $U/q$ stays at its central value one and $J=rD$ is
nondecreasing from zero. Thus $[(q^2-1)/r^2]'=2D/r^3\ge0$,
which gives the required bound. The proof only needs the two
inequalities displayed above. No monotonicity of the second quotient
between interior points is necessary.

The lapse bound gives $r_a/r_b\le x_a/x_b$ and

$$
 s_b=\int_0^{r_b}\frac{g}{q^2}\,dr
 \ge\int_0^{r_b}\frac{dr}{1-x_b^2r^2/r_b^2}
 =\frac{r_b u_b}{x_b}.
$$

The work consequently satisfies

$$
 \frac W\gamma=\int_{r_a}^{r_b}\frac{g}{r^2}\,dr
 \ge\frac1{r_a}-\frac1{r_b}
 \ge\frac{x_b H}{r_b}\ge K H .
$$

An independent **upper bound $Ws_b/\gamma\le u_b H$** saturates
every inequality. Equality of the time integrals forces $g=1$ and
$q^2=U^2=1-K^2r^2$ throughout by continuity. Thus the effective
curvature is $\Lambda_{\rm eff}=3K^2$ through $r_b$. This determines
a physical scale given a calibrated central clock. It makes no
extension beyond the measured ball. If the normalized product is at
most $M\ge1$, then $x_b/M\le K r_b\le x_b$. That finite tolerance
alone does not force pointwise curvature.

For the [catalogue gap labels](../../catalogue/README.md#a-circle-the-three-measurements-do-establish)
$x_a^2=1/6$, $x_b^2=7/36$ the equality prediction is
$Ws_b/\gamma=0.08602180867$. The gaps still require a stationary
clock identification. The booked circulation, central echo and
capacitor work are distinct measurements.

## Why the inner clock matters

Suppose only $q_b,s_b$ and the central half echo $s_a$ to the inner
shell are available. A constant-curvature patch predicts
$W/\gamma=K[\coth(Ks_a)-\coth(Ks_b)]$. Neither sign of a departure
is universal. Fix $\kappa=7/36$ and $r_b=1$ in chosen units. For
$n=4$ or 64 set $e=\kappa/(n-2)$ and

$$
 f=U^2=q^2=1-(\kappa+e)r^2+e r^n .
$$

Both profiles have a regular centre, $f(1)=1-\kappa$ and
$f'\le-\kappa r$ on $[0,1]$. The radial null contraction vanishes,
$D=\kappa r^n/2$ and $J'=\kappa(n+1)r^n/2\ge0$. Choose the inner
station by its echo $s_a/s_b=u_a/u_b=0.9156927568\ldots$ using the
catalogue numbers above solely to set this ratio. The actual inner
lapse is free. Here $s(r)=\int_0^r dt/f(t)$ and $W/\gamma=1/r_a-1$.

| Power | Enclosed inner radius | Actual work divided by one-clock prediction |
|---:|---:|---:|
| 4 | [0.925297577, 0.925297578] | [1.0225076, 1.0225077] |
| 64 | [0.925937565, 0.925937566] | [0.9994821, 0.9994823] |

Convex interpolation of the two functions $f$ preserves all those
signs. In particular $D=1-f+rf'/2$ remains strictly positive off
the centre. The echo-selected inner radius and work vary continuously.
Some nonconstant-curvature profile therefore passes the equality
test exactly. Rescale all lengths to match any fixed $s_b$.
The two times then agree across the examples and the work ratio is
unchanged.

[check.py](check.py) uses rational arithmetic. Integrating the first
16 powers of $1-f$ leaves a positive time error at most
$r\kappa^{16}/(1-\kappa)$. Integer square-root brackets and the
positive series for $\operatorname{atanh}$ enclose both labels.
The script verifies the inner radius brackets before rounding each
work ratio outward. Run from the research repository root with

~~~sh
python3 -B model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/capacitor/clocks/check.py
~~~

## What can the actual field readings resolve?

**Two prompt echoes.** On the equality branch the two catalogue gap
labels predict a definite ratio of central echo durations, independent
of the charging work and of any common clock conversion,

    s_a / s_b = atanh(√6/6) / atanh(√7/6) = 0.9156927568…

This cannot be a ratio of two finite positive integer counts with a
common uniform duration. The [earlier echo argument](../../../loop_time/README.md#why-the-list-is-complete)
applies directly. For a rational ratio p/q we would have
[(6+√6)/(6−√6)]ᑫ = [(6+√7)/(6−√7)]ᵖ. Changing the sign of √6
while fixing √7 in their biquadratic field inverts only the first
side, impossible since it exceeds one. With at most 32, 256 or 1024
counts on the outer return, the nearest ratios are respectively
11/12, 76/83 and 706/771. The last differs by only 0.00000115.
Only errors below the separation can distinguish those readings.
A time reconstructed from measured phases can be fractional.

**Charging work and one central echo.** Test the direct identification
of each [three-link work](../cuts/README.md) with the spherical work
and of the [field step](../../catalogue/phase/README.md) with a
central time interval. Use the same illustrative unit conversion
γ = 1/(2 × 137.036) as the [annulus test](../README.md). For a
round trip lasting n steps of 1/3, the half time is n/6. With
W = 1/12 the equality would require n between 0.0225983 and
0.0225984, below even the shortest nonzero full count.

For the [38 reconstructed charges](../layers/README.md), scale the
quadratic response to one electric unit, three charge thirds. A
cut with m crossings gives W = 1/(4m). Equality would require

    m/n = 1/(24 γ u_b H) between 132.753 and 132.754.

All 38 cuts have at most 138 crossings. Hence n could only be one,
which would require a noninteger m. A value of 133 is present at
layer 35 and is within 0.2% of the requirement for n = 1. No such
central echo was observed. This near match cannot identify a shell.
[Exact interval checks](test_clocks.py) use the archived origins,
the calculated work records and those supplied unit assumptions.

The first exclusion needs exact gap labels and integer durations.
The second additionally tests a specific energy, charge and time
conversion. Neither excludes a calibrated proper clock with fractional
readings or disproves a physical value of Λ.
