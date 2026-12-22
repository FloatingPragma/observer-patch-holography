# Could a moving hand read a single depth?

**Update.** The frozen prediction at 0.871 [failed on fresh
records](../compass/README.md) in both panels. In a [retrospective
comparison](POOLED.md) other common fractions survive on those new
starts alone. No constant fraction survives on the two series combined.

**2a · 2b.** On the earlier random Thread spheres, the detector
signs disfavor sampling the longitudinal electrical response at
the boundary of a proposed ball. A sample at **0.871 of its radius**
survives the comparison separately in both panels. We chose this
number after examining both intervals. The original surface response
and an integral over all depths still give identical predictions.
No physical radius, third spatial dimension or gravity follows.

[Plan](PLAN.md) · [Scores](result.json) · [Calculation](depth.py)
· [Matrix check](verify.py) · [Tests](test_depth.py)

## Evidence and question

Use the [same nine complete settlements and sealed records](../passage/PHASE.md)
as the electrical phase test. The L3 start is 1563001. The eight L2
starts are 1562001 through 1562008. Receiver 0 at seal can use the
comparison reports from other homes. The last home verifies the same
history. The first 22 active labels delimit the analysis window.
The reference increment at each origin is $\pi/(6\log 3)$. Equal
labels select protocol comparisons. Giving them simultaneous meaning
in a ball is an additional hypothesis.

The first instrument is the next opening average on each seam,
calibrated against the measured changes of load, with static offsets
removed. Keep its [measured gain](../passage/calibration.json) per
start. The second instrument is the release sign of each moving
hand under the [original selection](../passage/PLAN.md), including
the permutation convention at like-charge encounters. Use every
observed crossing, including neutral motion after cancellation.
The opening differences supply the turns. The answers play no role
in selecting tracks or estimating the gain. Calibration can use
later reports than a given release. The signs have already been
examined, so this comparison is retrospective.

## Two observations of the same proposed ball

The [microphysics paper](../../../../paper/screen_microphysics_and_observer_synchronization.tex)
derives the discrete Coulomb solution in one cell in its proposition
on Coulomb's law. The [finite Green theorem](../../../../Lean/Screen/DiscreteCoulombGreen.lean)
uses the twelve ports. Here we use the analogous projection on the
home graph. The [shell theorem](../../../../Lean/Geometry/InverseSquareShellLaw.lean)
requires a radial reading and flux normalization on a three-dimensional
carrier. A common current alone does not identify such readings.

Let $D$ orient edges with a plus at the lower home. From $DD^\top$
take a nonconstant eigenmode of eigenvalue $\lambda$, and assign
$\nu(\nu+1)=2\lambda/\lambda_1$, using the first positive eigenvalue.
This is the [finite angular convention](../radial/README.md).
It includes noninteger degrees. The lowest positive group plays the
role of the dipole. Supply a flat, source-free, isotropic interior,
quasistatic at each close. Identify the change in load since opening
with outer normal flux, up to overall gain. For radius fraction $s$,
the regular potential is proportional to $s^\nu$.

With unit outer normal flux the radial equation is
$(s^2 f')'=\nu(\nu+1)f$ with $f=s^\nu/\nu$.
The relative contribution to angular side flux per unit $s$ is
$m_\nu(s)=(\nu+1)s^\nu$. Its integral is one in every mode.
Thus even a perfect total-flux meter cannot separate this ball
from the original surface law.

For the hand alone, suppose each crossing samples the angular
field on a local shell at the same fractional depth.
Keep the dipole response fixed at the meter's strength.
This extra calibration removes any common geometric factor. The
relative longitudinal transfer is then

$$
R_\nu(s)=\frac{m_\nu(s)}{m_1(s)}
         =\frac{\nu+1}{2}s^{\nu-1}.
$$

At zero take the normalized limit. A strictly local interpretation
at the centre would need its own calibration. In particular, $s=1$
denotes this ball's boundary gradient. The surface Gauss model has
transfer one at **all** degrees. The two hypotheses make different
predictions even though both refer to a screen.

There is a finite distinction. For $\nu>1$ the unique radius giving
$R_\nu=1$ is $(2/(\nu+1))^{1/(\nu-1)}$. This increases strictly with
$\nu$ because $\log(1+x)/x$ decreases for $x>0$. Two distinct
degrees above the dipole therefore cannot both reproduce the full
integral at one radius. Conversely, a distributed response with
weight $2s\,ds$ gives $\int_0^1 2s R_\nu(s)\,ds=1$ for every degree.
Integrate the field before the nonlinear detector. This last equality
is an exact ambiguity, regardless of the number of signs collected.

## From delivered comparisons to a sign

For a normalized eigenvector $v$ let $q_k$ denote the home loads at
close $k$ and $q_0$ the opening loads. Write $a_t$ for the hand's
home after all appointments in write $t$. Sum the following over an
eigenspace to get the hand's phase coefficient $w_\nu$.

$$
\frac5{18\lambda}\sum_{t=2}^{t_{\rm read}}
 (v_{a_{t-1}}-v_{a_t})
 \sum_{k=1}^{t-1} v^\top(q_k-q_0).
$$

Within one write the gradient contributions telescope. A close
can first affect a crossing on the next write. The factor $5/18$
comes from the triplet and doublet charges and the calibrated drift.
A central gradient cancels in each oriented loop, leaving the
transverse calculation unchanged under this conditional comparison.
The [phase derivation](../passage/PHASE.md) explains these operations.

Let $a,b$ be the final triplet and doublet components from the unit
forecast, with the detector direction absorbed in $b$. At gain $g$,
the positive-sign probability on the shell is

$$
p_+(s)=\frac12\left|a\exp(i\delta(s))+b\right|^2,
\qquad \delta(s)=\sum_\nu w_\nu\big(g R_\nu(s)-1\big).
$$

The reference sets every $R_\nu$ to one at the same gain. We hold
all free turns, pulse settings, appointments and detectors fixed.
Only the comparison of preparation, transport and detector is
measurable. A change of phase convention must transform all three.

## Results and coverage of the whole radius interval

For the observed sign on trial $i$, take the corresponding positive
probability or its complement. Sum
$\log[(p_{i,\rm ref}-10^{-7})/(p_i(s)+10^{-7})]$.
Keep scores at most $\log(200)=5.2983\ldots$ in each panel separately.
The unit-gain rows check sensitivity to calibration.

| Panel | Gain | Signs | Outer interval | Inside interval | Score at 0.871 | Score at 1 |
|---|---|---:|---|---|---:|---:|
| L3 | Measured | 127 | [0.86444, 0.90113] | [0.86707, 0.89910] | 4.559 | 21.484 |
| L2 | Measured | 217 | [0.50604, 0.87366] | [0.50702, 0.87219] | 4.982 | 28.177 |
| L3 | Unit | 127 | [0.86682, 0.89692] | [0.87043, 0.89416] | 5.003 | 24.143 |
| L2 | Unit | 217 | [0.49725, 0.88141] | [0.49817, 0.87866] | 4.339 | 25.613 |

For a specified shell and conditionally independent detector signs,
the reference likelihood divided by that shell likelihood has
expectation at most one under the shell model. The padding is
adverse to exclusion. This explains the scale of the comparison
for fixed hypotheses, conditional on the gain and settings. The
retrospective choice of the family and the illustrative radius
precludes claiming a new confirmation. No joint fit across levels
has been made.

**Interval check.** For $l\le s\le u$, every transfer lies between
its endpoint values by monotonicity. Use their componentwise mean
to calculate a phase centre. The radius of its allowed variation
for each hand is at most

$$
B=\tfrac12\sum_\nu |g w_\nu|\,[R_\nu(u)-R_\nu(l)] .
$$

The interference term is $\Re(a\bar b\exp(i\delta))$, so either
sign probability lies within $|a\bar b|\min(2,B)$ of its value
at the phase centre. Intersect with $[0,1]$ and use opposite ends
in the denominator to enclose the score, adding $10^{-7}$ guard
on each side. Discard an interval only when its lower score bound
exceeds the threshold. Keep it inside when its upper bound is
below or equal. Bisect all uncertain intervals through depth 14
and include the remaining boxes in the outer set. This proof uses
exact arithmetic and does not assume bounded derivatives at zero
or a single peak. Numerical cross-checks support the tolerances.
There is no formal proof of floating-point error.

The [independent reader](verify.py) rebuilds adjacency from shared
face corners and uses a second eigensolver. It contracts signed edge
impulses against every oriented crossing. The largest disagreement
per eigenspace is below $2.3\times10^{-12}$ radians. Recomputing
full hand and link matrices at the measured gains and radii 0,
0.871 and 1 agrees within $4.5\times10^{-13}$ in probability on all
344 signs. The [controls](test_depth.py) also exercise repeated
peaks, fractional powers at zero and integration of the response.

## What remains ambiguous

The same transfer is a spectral function of the surface Laplacian.
One can apply it on the surface with no radial coordinate. Changing
the dipole calibration, assigning a different angular spectrum or
allowing different depths on different crossings changes the test.
A physical range would require independent timing or transverse
calibration that breaks this equivalence. The inequalities above
apply to the supplied ball and instrument only.

## Replay

Use the [verified Passage exports](../passage/REPLAY.md) from the
repository root. The script reads the actual delivered comparisons,
opening measurements and signs. It checks both integrated references
against the previous forecasts on all nine starts.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m model.candidate_laws.unison_thread.shell.depth
python -m pytest -q model/candidate_laws/unison_thread/shell
~~~
