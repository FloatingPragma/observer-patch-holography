# What would a light beam have to do?

**2a · A source measurement.** Six of the eight settled Spindle
histories individually resolve positive squared electric signal
in the incoming reading. All four larger spheres do. With a
specified scalar source and gravitational law this predicts a
minimum decrease of optical expansion for a family of narrow
beams. The coupling is unknown.

**2b · A separate measurement is missing.** The receivers have
no independent areas of the same beams. Exact de Sitter geometry
has zero null Ricci curvature and cannot supply the required
response. A perturbation about that background could. This test
does not determine the perturbation or establish gravity.

[Records and source estimate](HORIZON.md) · [Conversion](focusing.py)
· [Bounds](focusing.json) · [Independent tests](test_focusing.py)
· [Lean inequalities](Fringes.lean)

## What is measured and what is proposed?

**1 · Repair.** Use the original eight [deliveries](manifest.json)
again. The paired receivers are 0 and 79 or 0 and 319. No change
to the repair or to the clocks enters this calculation. Take
the direct projection $w=X$ of the measured electric increments
in the [incoming signal test](HORIZON.md). Use the more conservative
one-sided quantile 2.539185, allocating 0.05 across eight individual
histories and their pooled comparison. The same nine limits apply
to every deterministic positive rescaling below. No independence
between the individual and pooled tests is needed.

The gravitational prediction requires the following extra premises.

* Calibrate the angular coordinate in the receiver's sky and the
  affine distance $\lambda$ along each corresponding null ray.
  The rate $K>0$ is per proposed central write.
* Identify the incoming **mean** field with a classical real
  conformal scalar in the stated normalization. Take its endpoint
  differences in the eight measured harmonics to be $K I_i$.
  Additional modes can be present. This uses the proposed horizon
  radius $1/K$ and the measured coefficients of $r\phi$. A perturbed
  geometry needs its own check of this conversion.
* Use this scalar alone besides a vacuum term, with conformal
  coupling $1/6$, positive gravitational coefficient $g=8\pi G_N$
  in units with light speed one, and $F=1-g\phi^2/6>0$. Assume
  the null component of the gravitational equation. Require
  $F'/F$ to agree at the two cuts. The smooth pulse example has
  zero derivatives at both. A general interpolation need not.
* Compare the same twist-free pencil without a caustic between
  the cuts. For the area derivative use the same affine scale
  at both ends of a given interval.

The [spacetime paper's null theorem](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2696)
uses null balance as a premise. In this calculation we use it
to predict an observation that could fail. To establish that
premise would require measuring the curvature response to the
same source or proving it from the law. One integrated inequality
cannot establish the full tensor equality.

## From the source to the area derivative

Use primes for affine derivatives and $R_{kk}$ for the null Ricci
contraction. In signature $(-+++)$ take the scalar action density
$-[(\nabla\phi)^2+R\phi^2/6]/2$. Its metric variation gives a null
stress $(\phi')^2-(\phi^2)''/6+R_{kk}\phi^2/6$. The derivative
term matters. For the distinction between local and averaged energy
see [Fewster and Osterbrink](https://arxiv.org/abs/gr-qc/0606009).
Substitution into null balance gives

$$
F R_{kk}=g(\phi')^2+F'',\qquad
R_{kk}=\frac{g(\phi')^2}{F}+(F'/F)'+(F'/F)^2.
$$

The vacuum term drops out. For a pencil with transverse Jacobi
matrix $D$ set $M=D'D^{-1}$. Differentiating and using geodesic
deviation gives $M'=-M^2-\mathcal R$, where the transverse tidal
matrix has trace $R_{kk}$. The area expansion is
$\theta=(\log A)'=\operatorname{tr}M$. Twist freedom makes $M$
symmetric, so $\theta'\le -R_{kk}$. Therefore
$B=\theta+F'/F$ satisfies $B'\le -g(\phi')^2$.

On one affinely calibrated interval $[a,b]$ set
$c=(\phi(b)-\phi(a))/(b-a)$. The derivative of $B+2gc\phi$
is at most $gc^2$, by completing the square. The mean value
theorem and equality of the endpoint corrections now give

$$
\theta(a)-\theta(b)\ \ge\ g\,\frac{[\phi(b)-\phi(a)]^2}{b-a}.
$$

[Lean](Fringes.lean) checks the algebra in
**Spindle.Focusing.improved** and proves the differential
inequality's endpoint implication in **Spindle.Focusing.beam_drop**.
The identification of the field, null balance, geodesic deviation
and endpoint calibration are inputs to this chain.
Integrating the expression for $R_{kk}$ directly gives the same
lower bound on $\int_a^b R_{kk}\,d\lambda$. Shear or the initial
divergence of a pencil can also decrease $\theta$. Measuring the
drop alone would not identify null curvature.

## Use the proposed clock once per interval

In the static background write $u=t-x$, $v=t+x$. The coordinates
$U=e^{Ku}/K$ and $W=-e^{-Kv}/K$ give radial metric
$-4\,dU\,dW/(1-K^2UW)^2$. On the past horizon $U=0$, $W$ is
affine. On each write use its own affine normalization, setting
$d\lambda/dv=1$ at its start. For $s$ the fractional label since
that start the interval length is

$$
L=\int_0^1e^{-Ks}ds=\frac{1-e^{-K}}K .
$$

Define the reading as the sum over intervals of the angular mean
of the drop, using the freshly normalized pencil in each interval.
This sum is not an endpoint difference over an entire history.
Orthogonality in $d\Omega/(4\pi)$ gives the lower bound
$g K^2\sum I_i^2/L$. For the [smooth interpolation](HORIZON.md)
a stronger bound uses $g K^2\int_0^1 e^{Ks}[30s^2(1-s)^2]^2 ds$
as multiplier by integrating the squared affine derivative. Both
formulas require those endpoint and affine assumptions to remain
true for the actual beams.

| History | Lower squared signal | Minimum drop divided by $g$ at hand rate |
|---|---:|---:|
| L1-6092 | 0.176 | 4.98 |
| L1-7092 | 0 | 0 |
| L1-8092 | 0.123 | 3.47 |
| L1-9092 | 0 | 0 |
| L2-6093 | 0.591 | 16.72 |
| L2-7093 | 0.155 | 4.37 |
| L2-8093 | 0.506 | 14.31 |
| L2-9093 | 3.945 | 111.52 |
| Pooled direct projection | 57.631 | 1,629.16 |

Values are rounded. The pooled bound uses all 420 active writes
together. The cancellation control gives zero. The hand rate
$2.99457$ gives a multiplier 28.269, or 63.350 with the smooth
pulse. At rate $10^{-4}$ the corresponding pooled minimum divided
by $g$ is only $5.76\,10^{-7}$. The flat limit has no finite
cosmological horizon with the assumed gain. The archive selects
neither the rate nor the coupling. These numbers have no SI
calibration.

**Controls and limits.** A separate numerical example integrates
the scalar stress and pencil equation directly. It checks the
inequality and shows that dropping the endpoint condition can
even reverse the sign of the integrated improved stress. This is
a mathematical control. No new simulated observer areas enter the
table. A prescribed exact de Sitter metric would give $R_{kk}=0$
on every ray, incompatible with the positive lower bounds for
this sole source at any positive coupling. Treating the incoming
field as a test signal avoids that conclusion but makes no
gravitational prediction. An independent record of beam shape and
affine area change, with a measured source normalization, would
distinguish these readings.

## What does the causal order leave undecided?

There is a direct control for the incoming reconstruction, extending
the [spacetime paper's clock example](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2728).
Inside the proposed chart choose a small open region away from
the sampled clocks, cuts and detector sites. Replace the metric
$h$ by $e^{2f}h$ and the conformal test scalar by $e^{-f}\phi$,
with $f$ smooth and supported in that region. In four dimensions
the conformal wave operator on the transformed field gives the
old wave equation times $e^{-3f}$. The angular boundary data,
observer clock readings, unparametrized light paths and causal
order all agree. At an interior point with $f=df=0$, however,

$$
\widetilde R_{kk}-R_{kk}=-2\,k^a k^b\nabla_a\nabla_b f.
$$

Take $f$ equal near that point to a signed multiple of a squared
local time coordinate vanishing there, times a cutoff. Either
sign of the change is possible. The two descriptions need not
both obey the proposed gravitational equation. This is precisely
why verifying the equation requires an extra premise. For example,
the transverse area at an interior cut scales by $e^{2f}$ there,
and an affine distance through the region changes by integrating
that factor along the ray. A causal set with only the matched
order cannot distinguish the two.
