# Can the same charged returns supply the overlap clock?

**2a · A and C can compare a clock contrast and a sign contrast on the same
charged fork.** At the middle setting below a shutter that sees only the
sharp first-return report can meet the proposed clock calibration on at
most 1.601% of ready launches, averaged over the two poles. Asking a
different question before reading the end reaches 29.48%.

**2b · One fixed shutter fails a geometric test.** Even granting the round
length and clock interpretation of the
[overlap construction](../../research/holography/common/settled/scopes/OVERLAP.md),
three such charged surveys cannot share its stationary spherical metric at
one common depth with the same shutter. The construction there adjusts
the shutter separately on each survey. Neither reader here establishes
an independent physical area, lapse or identification of a source of gravity.

## The two records

Use [World fork 204](../row_27/TWO_PORT.md), shot 0 of
`20261216-v5-r13952-02`. The [receipt](clock_aperture.json) gives the
manifest SHA-256. Seven receivers register the path D B A C H J, suffixes
782, 777, 730, 731, 728, 776 added to 1600534000. Use the same prepared
charge orders, one label 1 among five 5s, fields +2 except HJ at +4,
and the first-return question at each AC appointment. Leave every
joint miss coherent. Isolation, preparations, repeats and questions
are supplied in this simulated follow-up.

* A and C record appointment $j$ and end. For starts at A or C
  (two extra AC turns to move A to C) the
  [arm amplitudes](../row_27/two_port.py) $f_j,h_j$ give masses
  $p_j=|f_j|^2,q_j=|h_j|^2$. Each splits equally between the two ends.
  Both masses sum to one by the return proof linked above.
* Before the final fixed AC rotation the map at $j$ is
  $\operatorname{diag}(f_j,h_j)$. Summing over appointments therefore
  preserves the polar sign and multiplies the transverse coherence by
  $c=\sum_j\bar f_j h_j$. For the $+X,+Y$ launches the total C minus A
  sharp frequencies give $\Im c,\Re c$. One AC turn prepares $+Y$.
  [The replay](clock_aperture.py) prepares $+X$ by additional CH and AC
  visits with two checks that H,J report background, joint success
  $1/2$. Use separate banks for incompatible sign questions.
* Remove the known output rotation and transverse phase in the sign
  coordinates. Input sign means $\rho n$, $|n|=1$, then yield
  $u=R(n_x,n_y,\gamma n_z)$ with $v=|c|=0.887662845$,
  $R=\rho v$, $\gamma=1/v$. Here `purity` in the receipt means Bloch
  length $\rho$. Polar attenuation is a mixture of opposite launches.
  The full angular relation is a linear prediction. The availability and
  spatial interpretation of a continuum of tilted inputs remain assumptions.

## One clock for three radii

A shutter accepts a report with probability $w_j$. For polar inputs
even an end-dependent rule reduces to its average over the ends.
It has no launch label. Put
$$
 m_j=(p_j+q_j)/2,\quad d_j=(p_j-q_j)/2,\quad
 \mu=\sum w_jm_j,\qquad \kappa=|\sum w_jd_j|/\mu .
$$
For a time-only shutter, opposite launches give success probabilities
$\mu(1\pm\rho\kappa n_z)$ after orienting the axis. On fresh repeats
the [record-high clock](../../research/holography/common/settled/skyflight/README.md)
predicts half the log ratio of these probabilities as its half mean
tick difference. This is a detection clock with a supplied normalization.
The numerical replay samples successes only.

Write $b=\sqrt{\gamma^2-1}\,n_z$. Matching $T=\operatorname{atanh}(s b)$
requires $s=R\kappa/\sqrt{1-v^2}$. Thus for one fixed shutter,
$x=R^2$ and $D=x/s^2=(1-v^2)/\kappa^2$ give **constant** $D$.
This also holds for any fixed one-copy acceptance effect on the same
linear inputs if it has the required angular form. Acceptance is affine
in $\rho n$, and that form forces its transverse coefficients to vanish.

Grant intrinsic round lengths $x|dn|^2$ and antipodal tangent agreement.
As in [the overlap proof, equation (1)](../../research/holography/common/settled/scopes/OVERLAP.md),
the azimuthal tangent fixes the transverse coefficient and antipodes
remove the radial shift. With $y=|u|^2=x(1+b^2)$ the meridional tangent
then requires
$$
 \frac{1+B(y)(y-x)}{f(y)}=\frac{D}{(x+D-y)^2}.
$$
The unknown radial coefficient $B$ and squared lapse $f>0$ make the
left side affine in $x$. The right side is strictly convex for
$0<D<\infty$, $y<x+D$. Zero contrast would require the left side to vanish
at every $x$, also impossible. Take $R=47,48,49$ divided by 64 and
$y=3/5$ inside all three ranges $x<y<x/v^2$. A shutter calibrated at
the middle to $x+D=1$ gives an outer interpolation minus middle residual
**0.02827579**. This is an exact-law exclusion within the stated
matching hypothesis. Radius-specific controls can evade it.

## Cost of meeting the middle setting alone

At $R=3/4$, $x+D=1$ asks for
$\kappa=\eta=\sqrt{(1-v^2)/(1-R^2)}=0.696201406$.
For sign $\sigma=\pm1$ and any $k\ge0$, the constraint
$\sum w_j(\sigma d_j-\eta m_j)\ge0$ implies
$$
 \mu\le\sum_j [m_j+k(\sigma d_j-\eta m_j)]_+ .
$$
Take $k=m_j/(\eta m_j-\sigma d_j)$ at $j=13,14$ respectively.
[Interval checks](test_clock_aperture.py) give upper bounds
0.016004856 and 0.00589674. After 256 visits omitted mass is below
$10^{-20}$, also bounding the omitted overlap by AM–GM. Accept 6 and
9, and just enough of 13 for equality (fraction 0.242953459).
This attains $\mu>0.016004854$.

**Control.** Keep only first appointments. The sharp report gives
$\mu=1/2$ but zero contrast. On separate copies first check that D,B,H,J
are background. Three further AC turns in the Y analyser undo the
terminal mixing and distinguish the polar inputs on these hits. Accept
one result always and the other with probability $(1-\eta)/(1+\eta)$.
Reject misses. This tuned comparison achieves the target with
$\mu=1/[2(1+\eta)]$. It needs access before the sharp end report.

The receipt counts $2^{22}$ ready trials per pole per reader. The six
frequencies agree with the predicted probabilities within 0.0016
simultaneously (Hoeffding failure below $10^{-8}$, including rounding
to 12 places). This band assumes the supplied settings and exact law.
The optimization bounds expectations, not finite samples.

From the RER root run

```sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_26
.venv/bin/python -B -W error -m "$p.clock_aperture"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_clock_aperture"
```
