# What part of the cost survives a change of coordinates?

**The electric term.** With the [central action and net work](WORK.md)
and a regular massless scalar, the original 40 histories and two
further panels of 48 each give a repeatable discrepancy on
settings chosen for sensitivity. It is a pooled result. The
individual tests below resolve no single history at their
simultaneous thresholds. The observer's comparison on one
[further booking](PROSPECTIVE.md) has a separate design.

[Initial plan](FLOOR_PLAN.md) · [Replication plan](VALIDATION_PLAN.md) ·
[Local readings](floor.json) · [External readings](validation.json) ·
[Independent checks](audit_work.json) · [Clock constraints](TRANSIT.md)

## 2a · The measurable inequality

Keep the first radial mode at each of degrees one and two, the
same area form, positive quadratic free generator and the same
electric gain. Permit a translation of the other coordinate at
every cut, arbitrary nonnegative extra energy and a common
nonnegative Robin coefficient or Dirichlet limit. For each real
component the [price](WORK.md) is at least $dP^2$, with

$$
d=(1-h^2k^2/4)\frac{\theta+2\pi n}{12\sin\theta}
=\frac{\theta+2\pi n}{24\tan(\theta/2)}.
$$

Use the componentwise minimum windings $(2,3)$ proved
[here](TRANSIT.md). The result also applies with common mass
when $v\ge2$ as in the original design. The travel check gives
weaker sufficient hypotheses. The prices refer to energy at
sampled closings, without charging any intermediate transients.
An independent change of the action or electric calibration
changes the test.

At any cut use the inequality $dP^2\ge d(2pP-p^2)$, for **any**
predicted signal $p$. Conditional on the settings this tangent
is linear in the reserved measurements. Even an inaccurate
direction gives a valid lower comparison with reduced power.
The nonlinear forecast selects the direction, cut and weights.
The evidence comes from the measured opening averages,
closings and loops on the settled sphere. In particular, the
statistic does not substitute the forecast for $P$.

### Two estimates and a shared error

Hold out the meters through the first 24 paired cuts or earlier
stop. Each pair consists of a closing and the following opening.
Use the earlier of any tied maxima of the predicted electric
floor minus the larger predicted budget. Form the paired electric
estimate $y$ and the increment estimate
$b=J-hk\widehat G$ for all those pairs. The latter uses the
imaginary loop channels at the start of the write. Its use
assumes the measured balance equation for the central force.
The paired-only test omits it. The initial electric signal is
zero under the preparation. For the backward difference matrix
$D$ with zero initial value,

$$
y=P+\epsilon,\quad b=DP+\eta,\qquad
\mathrm{Var}(\epsilon)=1.5I,\quad
\mathrm{Var}(\eta)=3\alpha(hk)^2I.
$$

With $s^2=3\alpha(hk)^2$ the combined estimator has precision
$H=I/1.5+D^\top D/s^2$ and value
$H^{-1}(y/1.5+D^\top b/s^2)$. It uses later meters within the
stated window. It is a retrospective estimate. The two noises are
independent conditional on the comparisons in the ideal instrument.

Sum the tangents, subtract the real opening potential and each
net work estimate. Some electric meters enter both terms.
[The first calculation](floor.py) collects coefficients on each
independent raw noise before squaring. [The second](audit_work.py)
uses a singular value decomposition, the opposite contact words,
cumulative increments and their full time covariance. It subtracts
twice the covariance with the work. For example $y_t$ shares
$f_{t+1}/4$ with source-first work and $(f_t+f_{t+1})/8$ with
midpoint work, in projected coordinates with unpaid terms zero.
The largest scaled difference in the readings, variances and
scores is below $2.3\times10^{-12}$ across 136 spheres. The earlier
work limits agree within $7.1\times10^{-14}$ in the same measure
$|\Delta|/(1+|\mathrm{reference}|)$.

## 2b · Which conclusions transfer between observers?

All 136 full Spindle settlements have matching deliveries at
0 and 319. Keep the origin clocks and price conventions of the
[work comparison](WORK.md). The [other 96](../wall_clock/REPLAY.md)
are the two clock panels from [PR 1380](https://github.com/FloatingPragma/observer-patch-holography/pull/1380).
The paired Loom controls share the electric readings and supply
no independent sample. The external history keys and all four
manifest hashes are checked by [the reader](validation.py).

Assign nonnegative weights proportional to positive predicted
gap divided by the larger variance. This tests a universal
allowance, which must also hold on preparations predicted to
be costly. It does not estimate an average over random openings.
Use a common weight for both prices. In each cell the first
number uses the source-first convention and the second uses
midpoint pricing. A score is measured excess divided by its
standard error. The lower limits refer to the weighted mean
shortfall for the combined estimate in action units.

| Sample | Positive weights | Paired score | Combined score | Lower limits |
|---|---:|---:|---:|---:|
| Original ball | 11/28 | 1.58, 1.73 | 5.29, 5.71 | 13.26, 17.32 |
| Clock | 2/12 | 2.11, 2.28 | 1.25, 1.70 | −58.80, −48.13 |
| Both local | 13/40 | 2.04, 2.22 | 5.44, 5.95 | 13.62, 18.20 |
| PR validation | 15/48 | 3.59, 3.87 | 4.52, 5.27 | 3.16, 10.67 |
| PR receivers | 12/48 | −0.37, −0.19 | 3.45, 3.97 | −7.72, −2.45 |
| Both PR panels | 27/96 | 2.09, 2.41 | 5.51, 6.38 | 9.45, 15.52 |

Lower limits round down. The local family uses the one-sided
normal threshold 4.02024 for $43\times8$ comparisons, the
external family 4.21254 for $99\times8$, each at 1%. This includes
all individual histories, both estimates, two prices and a
one-turn control with no positive predicted gap. Neither the
clock group nor the PR receivers group passes on its own.
The **unweighted** combined scores on all 96 are −5.97 and −5.14.
The shortfall is specific to the sensitive preparations.
Where both lower bounds are positive they exclude every **fixed**
convex mixture of the prices by linearity. A convention that
changes by cut or sphere is outside this pooled test.

The risks describe ideal detector noise for these specified
comparisons. They carry no allowance for exploratory choice
of the physical model, shared calibration error or changes in
the acquisition protocol. This comparison assumes independence
between separately booked spheres. It is a constraint on one
proposed law of inference across preparations. No individual
observer is assigned the records of those other spheres.

### Can one receiver do this across several closings?

In the [follow-up plan](HISTORY_PLAN.md), use all the same
paired cuts in one history. Write $g$ for the predicted gaps
against the larger allowance, $C$ for the mean of the two full
covariance matrices. [Choose weights](history.py) by minimizing
$w^\top Cw/2-w^\top g$ over $w\ge0$, then normalize to sum
one. Omit an empty design. The [raw check](history.json)
recomputes the weighted excess and variance with each step's
work multiplied by the sum of weights at and after that step.

For $(2,3)$, 40 histories have a positive design. The largest
smaller score is 3.53 on L2-761203. For $(2,2)$, 21 have a
positive design and the largest smaller score is 2.88 on
L2-721112. Neither reaches 4.12693 for $136\times4$ tests at
1%. The conditional calculation from the settings alone places
the $(2,3)$ floor over both prices and both full-field costs at
some early cut on 33 histories. On 15 of those the hand trips
alone force at least these turns even with a free common mass.
That calculation is distinct from a resolution by the noisy
meters.

**What would change the result?** Identify a separately measured
source of boundary work, change the modal calibration with an
independent clock or use a detector that resolves the radial
ambiguity. The failure here concerns the jointly priced first
radial modes. Neither a quantum continuum nor a gravitational
response follows solely from those two angular predictions.
