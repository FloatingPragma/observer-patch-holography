# Which area would a receiver infer?

**2b · Conditional prediction.** If the [displaced field](FIELD.md)
is the only source in the linearized Einstein constraint,
its local relative entropy fixes a scalar-corrected area
deficit at fixed ordinary volume. The deficit is positive
on the time average for 134 of the 137 histories at the
stated precision. The ordinary area can move the other way.
No receiver measured an area in this comparison.

[Input powers](../regular_ball/optics.json) · [Propagation](trial.py) ·
[Limits by history](trial.json) · [Finite algebra](Diamond.lean)

## Keep the area term

Use the unit ball, flat leading metric, normalized scalar and
action $\lambda$ of the field comparison. All integrals are
on one cut. Write

$$
 w=1-r^2,\quad
 K=\tfrac12\int_B w(|\nabla\phi|^2+\phi_u^2),\quad
 I=\int_B\phi^2,\quad T=\int_{\partial B}\phi^2
$$

for the coherent mean. Subtract the vacuum expectation in
the stress. The conformal improvement contributes
$-\int_B w\Delta\phi^2/6=I-T/3$ by two integrations by
parts. The [ball constraint](../regular_ball/VOLUME.md#a-finite-radius-calculation)
then gives, at zero coupling $g=8\pi G_N$,

$$
 D_J=V'-A'/2=(K+I-T/3)/4.
$$

A prime denotes a derivative in $g$. The area and volume
are ordinary proper measurements in the conformally coupled
description. A small boundary adjustment to hold $V$ fixed
does not change $D_J$. This is a finite-radius weak-field
calculation, related to the [first law of causal diamonds](https://arxiv.org/pdf/1812.01596#page=20).
It predicts no time trend by itself.

If the gravitational action has curvature coefficient
$(1-g\phi^2/6)/(2g)$, consider the corresponding Wald area
$A_W=A-gT/6+O(g^2)$. This extra surface term matters for a
[nonminimally coupled scalar](https://arxiv.org/abs/1610.02261).
At fixed **ordinary** volume the comparison becomes

$$
 D_W=V'-A_W'/2=(K+I)/4,\qquad -A_W'|_V=(K+I)/2 .
$$

Changing the metric itself by the
[Einstein frame transformation](../regular_ball/GRAVITY.md)
also changes the ruler for volume. To first order
$V'_E=V'-I/4$ and $A'_E=A'_W$, giving $D_E=K/4$.
All three predictions concern different comparisons.

For the free massless scalar the relative entropy of the
coherent displacement with respect to the vacuum on the
causal diamond is
$S_{\rm rel}=\pi(K+I)/\lambda$ by
[Longo and Morsella, Corollaries 5.5 and 5.6](https://arxiv.org/pdf/2012.00565#page=19).
Here the spatial dimension is three, the canonical energy
uses the unimproved gradient and velocity, and the mean
in unit action is $\phi/\sqrt\lambda$. The prescribed source
has no support in the diamond. One can use smooth compact
Cauchy data agreeing there and evolve freely for the local
comparison. At the supplied area price $2\pi/(g\lambda)$,
the leading entropy cost of the corrected deficit is
exactly $S_{\rm rel}$.

**This identity alone cannot establish the OPH entropy premise.**
Relative entropy quantifies distinguishability from the
reference. A displacement preserves the covariance and
hence the entropy of a regulated Gaussian reduction.
The OPH [stationarity theorem](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2360)
uses a change in entropy along a preparation path at fixed
volume. It also needs an independently identified boundary
and common price. Replacing that change by relative entropy
would assume the missing implication. The [fair split](FAIR.md)
tests a specific proposal for such a path.

## From a noisy electric reading to lower limits

For component $j$ let $a_j(r)$ denote the radial mean. Assume
only that the smearing in [the instrument](FIELD.md) gives
$P_j/B_j=\int r^2 f_j a_j\,dr$. Define
$N_j=\int r^2 f_j^2\,dr$ and $M_j=\int r^4 f_j^2/w\,dr$.
Cauchy–Schwarz, first on the angular gradient and then on
the field norm, gives

$$
 K\ge\sum_j\frac{\ell_j(\ell_j+1)P_j^2}{2M_j B_j^2},
 \qquad I\ge\sum_j\frac{P_j^2}{N_j B_j^2}.
$$

Other harmonics can only increase the two left sides.
A weaker bound even drops the specified smearing. Assume
the same local channel acting on the displacement and on the
vacuum, with no separate signal input. Suppose the paired
electric averages have equal Gaussian covariance $1.5\,I_8$
and respective means $P$ and zero. Monotonicity under this
measurement gives $S_{\rm rel}\ge\sum_j P_j^2/3$, hence
$D_W\ge\lambda\sum_j P_j^2/(12\pi)$. This comparison uses
the single-cut marginal, with fresh uninformative apparatus
in the two preparations. It cannot charge distinguishability
carried by a separate record of the drive to the field.

Take each history's [simultaneous 99% electric power limits](../regular_ball/OPTICS.md)
on 14,959 paired cuts. The input file has SHA-256
`cbbcd9c270c9704c61017645200f79e4b57015da26cd52fdd26c9522625694af`.
Use the means of the squared signals over the paired cuts of
each sphere, with the exact native meter variances. These limits
also apply to the covariance-matched apparatus. The independent
electronics approximation would need different limits.

| Mean lower bound | Range over 134 positive histories | L2-788093 |
|---|---:|---:|
| $D_W$ with calibrated smearing | 0.00513 to 0.43934 | 0.23141 |
| $D_E$ with calibrated smearing | 0.00397 to 0.27803 | 0.15274 |
| $D_W$ from local distinguishability alone | 0.000000491 to 0.00002974 | 0.00001691 |

L2-426093, L2-460093 and L2-502093 have zero lower
bounds. The numbers are in the supplied units, per unit
coupling. They apply at leading order and do not determine
$G_N$ or the measured time evolution of a volume.

## How ordinary area can evade the test

At one cut add a monopole with zero velocity and radial
profile
$A\log((1+\epsilon)/(1-r^2+\epsilon))/\log((1+\epsilon)/\epsilon)$.
It is smooth through the centre and can be extended smoothly
past the unit surface with compact support for every
$\epsilon>0$. Its trace is $4\pi A^2$. At fixed $A$, its
$I$ tends to zero by dominated convergence and its $K$ is
$O(A^2/\log(1/\epsilon))$ by integrating the squared radial
derivative with weight $w$. Its angular projections vanish
even under free propagation. Against a pure dipole and
quadrupole the three integrals add. Taking $A$ large enough
and then $\epsilon$ small reverses the sign of $D_J$ at that cut.
This example uses unrestricted additional field data and
can require large unweighted energy. A measured energy
budget or a detector sensitive to the surface monopole
could distinguish it. The example makes no claim about
producing the extra data by Spindle.
