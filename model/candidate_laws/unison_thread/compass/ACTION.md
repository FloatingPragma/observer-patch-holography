# Can the ball and surface have the same energy reading?

**Yes.** A linear radial weight on a specified harmonic continuation
reproduces the surface cost **and** its variation for every angular
mode. The later signs strongly disfavor the unweighted version.
The conformal diamond shape survives on these records. These are
different prescriptions for reading an assumed interior.

[Retrospective plan](ACTION_PLAN.md) · [Measured signs](README.md)
· [Calculation](action.py) · [Results](action.json) · [Checks](test_action.py)

## 2a · Two instruments, one quadratic form

Use the [same origin clocks and measurements](README.md) and the
[finite electric work identity](../passage/WORK.md). The opening
meter measures a total longitudinal component. The crossing phase
of the hand is $5/3$ times a directional derivative of the
quadratic cost $Q(x)=\sum x_i^2/12$. Index the electric amplitudes
in orthonormal gradient coordinates and by close. The path fixes
the direction $k$. At gain $g$ differentiate $Q(gx+zk)$ at zero.
The direction is a unit **field** displacement. Moving the gain
outside the entire perturbation would multiply by $g^2$ instead
of $g$. The actual hand supplies a binary outcome. No continuous
intervention or direct measurement of energy is presumed.

Give both instruments a proposed [flat harmonic ball](../shell/README.md)
with unit outer radius. In each nonconstant angular mode use
$L=\nu(\nu+1)=2\lambda/\lambda_1$. The graph permits noninteger
degrees. Treat them as a finite angular model. This does not
produce smooth harmonics of a round continuum sphere. Assign
unit outer normal flux to $f(r)=r^\nu/\nu$. For a load change
$q_i$ the amplitude multiplying $f$ is
$\sqrt{2/\lambda_1}\,q_i=\sqrt L\,x_i$, where
$x_i=q_i/\sqrt\lambda$. The integral of the angular side flux
then reproduces $x_i$. This is the meter response.

With a radial weight $w$ the ratio of the proposed cost to the
surface cost in this mode, before any dipole normalization, is

$$
 B_\nu(w)=L\int_0^1 w(r)(r^2 f'(r)^2+L f(r)^2)\,dr
  =(\nu+1)(2\nu+1)\int_0^1 w(r)r^{2\nu}\,dr .
$$

For **$w=2(1-r)$**, $B_\nu=1$ identically. By polarization the
derivative in every measured direction also agrees. This explains
how a depth description can be consistent with all these records
even when the measurements cannot establish depth.

| Weight up to scale | Ratio $B_\nu/B_1$ used in the hand |
|---|---|
| Uniform | $(\nu+1)/2$ |
| Linear, $1-r$ | $1$ |
| Diamond, $1-r^2$ | $5(\nu+1)/(2(2\nu+3))$ |
| Squared, $(1-r)^2$ | $5/(2\nu+3)$ |
| Product, $r(1-r)$ | $5(2\nu+1)/(3(2\nu+3))$ |

The quadratic shape comes from the temporal component on the
central slice of a flat causal diamond
([Jacobson, equation 10](https://arxiv.org/pdf/1505.04753)).
Using its **variation as the hand phase** is an additional
hypothesis. The [small-ball integral](LATE.md) can be considered
independently of how a hand couples.

### What this identity permits

* It is a weighted observable on the fixed harmonic solution.
  Extremizing the weighted functional instead would give
  $(wr^2 f')'-wLf=w'r^2 f'$ evaluated on this solution. The
  right side need not vanish. In particular the linear weight
  has a cusp as a spatial scalar at a regular centre. It supplies
  neither a smooth lapse nor a new self-consistent field equation.
* Integration by parts with $s=r^2$ expresses $B_\nu$ as an
  integral of the [shell response](../shell/README.md)
  $(\nu+1)s^{\nu-1}/2$ against
  $-s w'(\sqrt{s})\,ds+2w(1)\delta_1$. For nonnegative decreasing
  weights the normalized measure is a probability distribution.
  A distributed sampler acting **before** detection can therefore
  have exactly the same effect. The variable substitution gives
  no measured radial map.
* For all positive integer degrees the moments determine an
  integrable weight up to normalization. Indeed the difference
  times $r^2$ integrates to zero against every polynomial in
  $r^2$, hence against every continuous function by polynomial
  approximation. On a finite graph there are only finitely many
  constraints. Even positive weights can be perturbed in their
  common null space away from the endpoints.

## 2a · How much uniform weight survives?

Keep the opening response fixed up to the same overall gain.
For the hand multiply each mode's phase by the ratio in the
table. A 160-node quadrature and [explicit propagation](../shell/verify.py)
independently check this procedure. The following log ratios
compare linear to each rival using the measured gain per start.

| Panel | Uniform | Diamond | Squared | Product |
|---|---:|---:|---:|---:|
| L3 | 43.751 | 2.514 | 26.651 | 13.267 |
| L2 | 47.844 | 1.394 | −0.354 | 7.463 |

Use $\log200=5.298$ as a descriptive benchmark. A second check
gives each panel a single unknown $g$ for both instruments. Include
the [Gaussian meter term](../passage/RATE.md) and compare the joint
likelihood to the prediction of unit linear response. This time
$g$ is varied over the entire real line.

* Mix **normalized** uniform fraction $f$ with linear fraction
  $1-f$. The outer bounds are $0\le f\le0.04981$ on L3 and
  $0\le f\le0.09083$ on L2. This fraction refers to dipole
  response. It is no bound on the fraction of mass in the interior.
* Every nonnegative nonzero quadratic weight vanishing at the rim
  is a positive combination allowing zero coefficients of
  $(1-r)^2$ and $r(1-r)$. With raw coefficients $A,B$ the
  normalized product fraction is $3B/(2A+3B)$. Linear gives 0.6
  and diamond gives 0.75. Outer bounds are [0.32128, 0.85108]
  on L3 and [0, 0.95459] on L2. Both values have gain witnesses.

### Enclosing the aliases

For fraction $f$ the phase adjustment is
$g[a+(f-f_0)b]-a$ with $a$ the unit phase, $b$ the phase
contracted with the slope from the table, and $f_0$ the
linear case. On a rectangle of half-widths $u,v$ in $f,g$
its variation from the centre is bounded by
$|gb|u+(|a+(f-f_0)b|+|b|u)v$. Multiply the smaller of this and
two by the fringe modulus for a probability error. Bound the
Gaussian penalty at the nearest gain. The Gaussian term alone
with all sign probabilities bounded by one confines possible
gains to the recorded outer radius about their pooled estimate.
Keep every rectangle which could survive. Stop refining a fraction
interval when the centre gain works on that entire interval.
`at_unit_gain` includes a further adverse $10^{-7}$ log guard.

This is a numerical enclosure with probability padding, following
inspection of the signs. The likelihood bounds assume calibrated
settings and conditionally independent Gaussian meter errors and
sign draws. The analysis leaves equivalence to a surface, absolute
units, propagation in depth and gravitational response open.
