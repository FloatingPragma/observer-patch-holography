# Two range increments replace extra speed samples

**OW-26, 27 and 28 · 2b.** One stationary observer can infer the sign of
the compact contribution from three speed estimates **and the intervening
echo history**. The two range increments also give uniqueness in the
exact model. A, B and C below are three events on one mirror's path.

**2a · Input.** Use only the first 64 increments in each
[synthetic clock record](radar.json), through radar times $0,1/2,1$.
The [reader](radar_range.py) takes no masses, initial velocities or later
returns. It uses the [radar assumptions](RADAR.md), including a freely
moving mirror, matched radial light echoes, calibrated proper intervals
and a static metric with reciprocal radial coefficients in areal radius.
The [World return tags](../row_27/occupied_mirrors.md) record visits to
fixed homes. They do not supply this experiment or a source coupling.

## What the two gaps decide

In radar time $T$ let $v=d\rho/dT$, $p=1-v^2$, $ds=p\,d\rho$.
Use $0=s_0<s_1<s_2$. The test family has
$p(s)=P_2(s)-B/(s+c)$ with $P_2$ quadratic or lower, $c>0$, $0<p<1$.
Here $B$ has the sign of the compact mass. Fit the quadratic $Q$
through the three $(s_i,p_i)$. Multiplying by $s+c$ and evaluating
at $-c$ gives
$$
p(s)-Q(s)=\frac{B(s-s_0)(s-s_1)(s-s_2)}
                  {(s+c)\prod_i(s_i+c)} .
$$
Where $Q>0$, compare its predicted range $\int ds/Q$ with the
measured $\Delta\rho=\int ds/p$. **Predicted minus measured on AB
and measured minus predicted on BC both have the sign of $B$.**
The two checks use overlapping data. Neither is an independent trial.

Suppose two admissible fits match the three pairs and both range
increments exactly. On each open interval the reciprocal profiles
have equal integrals, so their difference vanishes somewhere inside.
Together with the three knots this gives five distinct zeros. Clearing
the two pole denominators in the difference of the profiles gives a
polynomial of degree at most four. Thus the profiles coincide. A genuine
pole fixes $c$ and $B$ uniquely. At $B=0$ the offset is undetermined.
This proves uniqueness conditional on existence, without a finite
precision guarantee for the pole location.

## Finite resolution

Use the [same timing and smoothness bounds](RADAR.md#what-survives-finite-timing)
with $\delta=2^{-38}$. Apply the speed stencil to each knot, with
resulting $p$ error $e_p$. Sum the step bounds separately over each
32-step width in $s$, giving error $e_s$ per width. Range increments
have error at most $4\delta$ from their endpoints.

For widths $y,z$ and knot values $a,b,d$, put $r=y/z$.
On the first segment, in unit coordinates,
$$
Q(u)=(1-u)a+ub+C u(u-1),\qquad
C=\frac{r}{1+r}\big[r(d-b)-(b-a)\big].
$$
Reverse the knots and widths for BC. Vary $r$ and $r/(1+r)$
independently over their endpoint bounds and both differences by
$\pm2e_p$. The expression is affine in each of these four inputs
separately. The greatest corner deviation $e_C$ thus gives a uniform
error $e_p+e_C/4$ on $Q$. Shift $Q$ by both error limits and verify
a positive lower bound $m$ for each shifted denominator. The rational
32-panel midpoint rule for its reciprocal has error at most
$$
\frac{2(|b-a|+|C|)^2/m^3+2|C|/m^2}{24\cdot32^2}
$$
by the second derivative bound. Multiply by the enclosed width.

| [Enclosures](radar_range.json) in millionths of a radar unit | AB | BC |
|---|---:|---:|
| Flat, uniform, extended | Each includes zero | Each includes zero |
| Compact | [176.7, 237.0] | [127.8, 185.2] |
| Mixed | [194.4, 261.6] | [145.5, 211.6] |
| Opposite | [−62.2, −13.1] | [−56.7, −5.5] |

The [checks](test_radar_range.py) independently integrate in radius.
At timing allowance $2^{-20}$ both opposite-arm intervals include zero.
Treating the compact point estimates as exact, two trial offsets
$.05,1.1$ match the three knots and AB range but miss BC by over
81 and 14 millionths respectively, in opposite directions. This control
concerns the summarized readings only. It does not establish a unique
offset at finite precision.

From the repository root run
`python -m model.candidate_laws.reciprocal_seam_v5.openwave.row_26.radar_range`.
