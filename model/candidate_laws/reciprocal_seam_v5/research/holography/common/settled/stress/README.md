# Measuring the exchange energy and moving the centre of the ball

**2a · A phase measurement.** On the neutral forks, an isolated pair
transfer alone misses the additive phase of an occupied pair relative to
a vacancy. On the same selected copies a third contact at B resolves it.
The return probability is **1/8**. Removing this energy while preserving
every isolated transfer gives **0.02145**. B's fifth contact predicts a
return probability **29/32**. These are finite v5 release predictions.

**2b · Which stress?** Suppose the two-home register supplies the entire
bulk entropy variation for every nearby ball containing exactly B,D.
Three equal-radius placements would then assign the changing source zero
integrated energy in flat space and **negative** integrated energy on a
static de Sitter slice. That rules out a common positive identification
with the measured exchange energy on those placements. Even a signed
stress perturbation obeys the test if its total is positive and it has
common support as specified below. The primary register can still match
one ball. The check isolates the measurement missing from that match.

[Instrument](charge.py) · [Receipt](readings.json) · [Controls](test_charge.py)
· [Finite moment identities](Stress.lean)

## Same source, independent release

Use Level 202 job 20261216-v5-r13952-02, seed 2026120202, shot 0,
[manifest](../../../../../cloud/receipts/level202-r13952/manifest.json)
SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
Take both held [one-neighbour D examples](../transverse/README.md)
in A,B,C,D order.

* 1429867984, 1429867987, 1429867856, 1429867986.
* 1542428622, 1542428610, 1542428617, 1542428433.

The one archived answer was D in the first case and C in the second.
The detector uses fresh copies of the sharp [fork preparation](../relay/README.md)
conditioned on the terminal letter. Put weight from A onto B or D at
the uniform reference. Each derivative of the entropy of the primary
three-word register is log 2. Each adds one unit of occupation to B,D
and changes no initial electric reading. The extra detector is applied
on separate copies. No record of its intermediate path is required.

Use B-terminal copies. Keep the neutral single and blank links, freeze C
and isolate the A–B, B–D tree in that order. Use the [v5 release](../../../../../SPEC.md#release-and-detection)
and ask for the occupied position at a prescribed B appointment on each
copy. Each active edge touches B. Trial lengths count B's own comparisons.

| B mark | A | B | D |
|---:|---:|---:|---:|
| 1 | 1/2 | 1/2 | 0 |
| 2 | 1/2 | 1/4 | 1/4 |
| 3 | 5/8 | 1/8 | 1/4 |
| 5 | 1/32 | 29/32 | 1/16 |

Take the symmetric pulse on one occupied pair to have generator
εI−gX relative to a vacant pair, X the exchange. Assume a common pulse
and no extra relative site phases. Isolated transfer gives F=sin²g.
At the third B appointment the return amplitude, up to an overall phase,
is (cos g)³ exp(−iε)−F. The two paths differed in whether B–D was occupied
at the intervening visit. For c=cos g positive the return rate W gives

\[
 \cos\epsilon=\frac{c^6+F^2-W}{2c^3 F}.
\]

With F=1/2 and W=1/8 this is 1/√2. Independent errors of 1/64 in F,W
still give 0.54 < cos ε < 0.90 by outward substitution. A zero offset
gives W=(3−2√2)/8. Recording the first split gives 3/8. Keeping A–C
active in the middle layer gives zero in the matched pulse. These
changes test interference and the choice of reference separately.
The fifth appointment is held from the inversion.

The registered nonnegative generator on the principal branch fixes
g=ε=π/4. The probabilities alone leave the sign conjugation and phase
aliases. On a sharp mixture the mean isolated B–D action in radians is
ε Pr(B or D). Thus the [primary compression](../relay/modular.py)
supplies β=4 log(2)/π per radian independently of an entropy fit to a
radius. Converting this action to energy requires a proper duration τ.
The cost in electric work is zero and gives no such clock. Coherent
increments, apparatus work and the stress of other fields are separate
comparisons.

## A translation test at every radius

Apply the [spacetime paper's normalized ball first law](../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L5361)
and [static spherical extension](../../nesting/curvature/README.md).
Grant unit proper separation for one local contact, ħ=c=1 and a common
time-symmetric rest slice. In curvature k², with kR < π/2, the predicted
slope at a ball centre o is

\[
 s(o)=2\pi\int \frac{\cos(kr_o)-\cos(kR)}{k\sin(kR)}\,dE,
 \qquad dE=\delta T_{uu}\,dV.
\]

The flat kernel inside the integral is (R²−r²)/(2R). Require the same
energy perturbation within the balls, with support there contained in
their intersection. A compensating change at A or C outside the union
is allowed. The common normal u is parallel on a totally geodesic slice.
Borrowing this geometric normalization is the physical hypothesis in
the test.

Place o halfway between B and D. For **every** 1/2 < R < 3/2 shift o by
±h on that geodesic with 0 < h < min(R−1/2,3/2−R). The
[exterior bound](../transverse/README.md) keeps A,C and the other homes
out under the same separation grant. The two inside sites remain
inside. There is no assumption that an observer resides at the centre.
The exact prediction for the transport of the centre is

\[
 \Delta=s_0-(s_++s_-)/2 =
 \begin{cases}
 \pi h^2 E/R & k=0,\\
 (1-\cos kh)\left(s_0+2\pi E\cot(kR)/k\right) & k>0,
 \end{cases}
 \quad E=\int dE.
\]

Indeed, averaging the two translated flat squared distances adds h².
On the sphere the two centre unit vectors average to cos(kh) times
the original. Dotting with any source unit vector proves the formula,
including off-axis signed perturbations. Consequently three equal
positive register slopes would require E=0 in flat space or
E=−ks₀ tan(kR)/(2π) in positive curvature. This contradicts
E=ε/τ for every τ>0 under the assumed identification. The calculation
does not depend on the source's width or energy normalization.

**Finite tolerance.** With nonnegative dE, the central kernel bounds
s₀ by its value at r=0 times 2πE. Hence Δ/s₀ is at least
(1−cos kh)/(1−cos kR) ≥ (h/R)², with the same lower bound at k=0.
The last inequality uses decreasing sinc. For R=1,h=1/4 even the best
fit to the three equal positive readings needs at least **1/31**
relative error. In general the bound is h²/(2R²−h²). The error is
relative to the measured common slope and must include all missing
degrees of freedom, collar and geometric errors. The simple bound
requires positivity throughout. The exact signed test needs only
positive total energy.

**Stronger site test.** Suppose the two independent derivatives
place their interior energy at B and D respectively. Divide the product
of the two near responses by the product of the two far responses,
using opposite shifts. Any fixed gain per source and any common gain
per centre cancel. The three-word register gives one. Geometry requires
at least

\[
 \left(\frac{R^2-(1/2-h)^2}{R^2-(1/2+h)^2}\right)^2 .
\]

Indeed the kernel is the integral from r to R of sin(kt)/sin(kR).
Compared with flat weighting, decreasing sinc enhances the inner
part at least as much as the outer part. At R=1,h=1/4 the bound is
225/49, requiring at least **4/11** relative error across the four
readings. At the midpoint alone an exact match forces
τ=π² f(R,1/2)/(2 log 2), where f is the lapse inside the integral.
In flat units at R=1 this is 2.6697805. An independently calibrated
clock can test this prediction. The receipt also inverts synthetic
translated readings that do obey the stress law and recovers positive
energy.

## What a moving observer has to add

All three translated balls use **one** normal. The seven first-receipt
journals likewise give no calibrated relative velocities. A distinct
test in the smooth local limit uses a traceless stress increment in a
matched orthonormal frame. At speeds ±1/2 along each of three orthogonal
axes, average the six contractions T(u,u). Flux terms cancel and the
spatial trace equals T₀₀, so the result must be 13 T₀₀/9. This predicts
a held frame average once the central contraction is measured. It
applies to local densities or the leading normalized smooth small-ball
slopes with controlled errors. Integrated energies, trace corrections
and finite atomic sources need their own transformation laws.

[Stress.lean](Stress.lean) checks the linear moment reduction, sign,
1/31 bound and six-boost identity. The geometric integral and support
argument are given above. [The OPH tensor bound](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean)
also needs the independent area response and ten calibrated timelike
contractions on a common stress. A fit to one privileged ball or
additional centre-dependent entropy from other fields remains possible.

## Replay

From the repository root with the project dependencies run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.stress
python3 -B -W error -m "$m.charge"
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_charge"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/stress/Stress.lean)
~~~
