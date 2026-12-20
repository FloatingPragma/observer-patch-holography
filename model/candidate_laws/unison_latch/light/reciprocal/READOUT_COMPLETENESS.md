# Which ball comparisons must the shell provide?

The [two-radius result](REGIONAL_WORK.md) constrains a specified
regional entropy reader and its proposed source scores. To apply
the gravity theorem we need a measured implication identifying
that reader with the physical modular pairing of the effective
ball. A finite criterion for this implication can be stated
without reconstructing every other property of the ball.

**The physical targets are observer readings.** Use only
admissible preparations, detector probabilities, agreed
calibrations and any proved predictions of their changes.

## 2a · A finite test of sufficiency for one predicted reading

Fix a finite-dimensional vector space $T$ of permitted infinitesimal
preparation comparisons at the specified reference. Its coordinates
can be the changes of an exhaustive probability table. Denote the
measured changes for the available readers by $M:T\to\mathbb R^m$.
Assume that $L:T\to\mathbb R$ is the linear response for the target
observable, such as a regional modular pairing.

The following are equivalent.

1. The available measured changes determine $L(t)$ for every
   $t\in T$.
2. $\ker M\subseteq\ker L$.
3. There is a vector of weights $b\in\mathbb R^m$ with
   $L(t)=b\cdot M(t)$ for all $t\in T$.

Indeed, two comparisons with the same measured changes differ
by an element of $\ker M$. If $L$ vanishes there, define a linear
functional on the image of $M$ by $M(t)\mapsto L(t)$. Any extension
of that functional to $\mathbb R^m$ represents it by $b$.
Conversely the displayed linear relation makes $L$ vanish on
the kernel. This proves the target identification on the admitted
domain. If the comparability premise fails, a kernel comparison
with nonzero $L$ gives two identical measured probability derivatives
and different target derivatives. This proof is about operationally
admissible variations; an inaccessible perturbation of a mathematical
representation cannot be used as a physical counterexample.

The [finite entropy first law](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean)
gives a linear response at a faithful reference on a specified
observable algebra. An independent preparation control can identify
that one response by testing the displayed factorization. Complete
tomography of all other observables is unnecessary in such a test.
For a joint regional entropy with a central record sector and
conditional noncommuting blocks, the comparison must still include
the modular scores of the sectors as well as any conditional block
response. The [within-sector clock obstruction](RECOIL_CONSTRAINT.md#2a-and-2b--which-modular-quantity-can-these-clocks-identify)
is one explicit case where knowledge of the flow leaves such a
linear response unidentified.

## 2a and 2b · The two-channel theorem and a finite-mode check

The recovery paper's [normal translation and patch theorem](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1240)
specifies the two compatible field readings $\alpha=\Phi|_{z=0}$
and $\beta=\partial_z\Phi|_{z=0}$, a regular free field with known
wave equation, and its calibrated time coordinate. The patch
algebra equality uses both readings across an open surface-time
strip extending from $-R$ to $R$. Its proof approximates arbitrary
ball smearing functions in the one-particle norm by successively
more spherical harmonics. The proof of the separate
[journal reconstruction theorem](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L878)
requires complete coverage of entering routes. Even full coverage
of journals establishes those record comparisons; the free-field
two-channel hypotheses are additional. A finite closing sample
at angular directions in the supplied chart has no demonstrated
bound on the omitted harmonics or time intervals in this proof.

There is a finite test for a proposed reconstructed band of real
field amplitudes $x\in\mathbb R^d$. Suppose the calibrated
surface detector readings of those amplitudes are $Mx$, all of
their pairwise covariances are measured, and the target weighted
stress is the quadratic score $x^TKx$ with $K$ symmetric. At a
fixed reference the covariance response $C$ on that band gives
the measured response $MCM^T$ and stress response $\operatorname{tr}(KC)$.
If every covariance perturbation of the band is permitted, this
stress response is determined exactly by those covariance readings
if and only if

$$K=M^TBM$$

for some symmetric form $B$ on the available readings. This is
the preceding finite criterion on the vector space of symmetric
matrices, using the trace pairing and the adjoint of
$C\mapsto MCM^T$. It also follows directly by cyclic invariance of
trace in the sufficient direction. For necessity, arbitrary
symmetric covariance differences can be made mathematical
differences of two positive covariances by adding a sufficiently
large positive background. Physical availability of the corresponding
preparations is the domain restriction.

If $K$ is positive definite on the admitted band, then $M$ must
have full column rank. If $Mv=0$ for a nonzero admitted mode,
a zero-mean Gaussian preparation with positive covariance $C_0$
and another with covariance $C_0+\epsilon vv^T$ have identical
Gaussian detector probabilities through $M$ and differ in the
target stress by $\epsilon v^TKv$. Such a mode must be bounded or
made independently measurable before a stress conclusion is
shared by the preparations. If the physical target has a null
direction shared by the detector, full column rank need not be
required. This finite comparison explains which additional band
measurement would close a particular source premise. It leaves
surface effective accounts welcome: a surface representation of
the same calibrated observable functionals gives the same
predictions on their domain.

### An exact response-null comparison for the supplied flat chart

The two actual selected sets have four and six home directions.
Even grant an ideal scalar value and one normal slope at each
station. On the supplied flat chart around 8, let $X_j=(x_j,y_j)$
be their projections onto the observation plane. For $m$ distinct
sample positions, consider the real harmonic polynomials in
$x,y$ of degree at most $n$ with basis

$$1,\ \Re w,\Im w,\ \ldots,\Re w^n,\Im w^n,
\qquad w=x+iy.$$

Their dimension is $2n+1$. With $n=2$ for the four points and
$n=3$ for the six points, there is a nonzero polynomial $u$ that
vanishes at every $X_j$: the $m$ evaluation constraints have
rank at most $m$. The polynomial has a nonzero gradient somewhere
in every open ball, since a constant nonzero polynomial cannot
vanish at even one sample. Extend the waveform to be independent
of $z$ and time. It solves the flat massless wave equation and
has $\partial_z u=0$ on the whole plane. It is therefore invisible
in both value and normal-slope readings at those sampled locations,
at every time on the observation interval. This is an explicit
null comparison in the admitted effective wave model, requiring
only the number of actual measurement positions.

If the comparison instead measures any first spatial derivative
at each sample, take

$$u(x,y)=\Re\prod_{j=1}^{m}(w-w_j)^2,$$

where $w_j=x_j+iy_j$. Both $u$ and its full first derivative vanish
there. It remains a harmonic nonconstant waveform. The product
construction works for any actual projected positions in the
supplied chart, without treating the finite shell fit as a
complete ball algebra.

These local polynomial solutions can be prepared mathematically
with finite total energy in the free-field model. At the initial
time multiply the polynomial by a smooth compact cutoff equal
to one on a ball enclosing the full domain of dependence of the
observed time interval and the targeted regional ball, with zero
initial time derivative. Finite propagation then preserves the
polynomial solution on that domain. For the flat conformal scalar
the classical stress of this static harmonic waveform gives
$T_{00}=(1/2-2\xi)|\nabla u|^2$ with $\xi=1/6$, obtained from the
usual improvement $\xi(\eta_{ab}\Box-\partial_a\partial_b)u^2$.
It is positive on an open subset of the ball. The ordinary
positive ball weight therefore has a strictly positive integral
of this stress. Equivalently, a coherent free-field displacement
by the waveform would give the same detector probabilities for
the finite value and slope instruments, with a different stress
expectation. Mixing such a preparation into the reference with
probability $\epsilon$ gives a linear change of the weighted
stress while the sampled probabilities remain identical. These
are theoretical preparation comparisons in the supplied free-field
class. Native Latch preparation and the identification of measured
electric and loop channels with these scalar instruments remain
unproved.

There are precise ways to close this ambiguity. An actual
independent displaced detector, a calibrated finite-band truncation
whose sampled response has the required rank, or a derived bound
on the weighted stress in the null directions would each constrain
these preparations. We need only resolve the allowed null modes
which could change the first-law pairing or the final observer
prediction. The full open-strip two-channel algebra in the OPH
theorem has enough readings to distinguish the constructed
waveform. No such implication follows from its finite samples
alone. This is a missing measurable premise, with the strongest
surviving alternative an effective wave account containing an
unsampled disturbance rather than merely a rescaled source.

## 2a · Which refinements can change the observed 929 count?

On L1 202612929, both [regional readers](REGIONS.md) use the
same 40 verified preparations, five placements times eight
orientations. Before the calibrated hand measurement, their
full measured reports are equivalent to the three classes
$A=\{9\}$, $B=\{5\}$, and $C=\{21,33,69\}$, together with the
three recorded offer signs. Each fixed orientation in classes
A and B has multiplicity one. The conditional probability of
each of 21, 33 and 69 is $1/3$ given the class C and orientation.

Consider *any* deterministic refinement of either of these
readers on this exact finite archive. A refinement can retain
additional measured distinctions among the 40 histories. It
must keep the underlying reference probabilities (one per
case, each $1/40$) and the original reader. The groups at A and
B are already singleton, and the group at C for each orientation
can split into groups of sizes $1,2,3$. If $d_o$ is the size of
the refined group containing placement 21 for orientation $o$,
the entropy derivatives for the two placement changes are exactly

$$s_{9\to5}=0,\qquad s_{5\to21}=-\frac18\sum_o\ln d_o\le0.$$

To prove this, the probability of the refined group containing
a case is its size divided by 40. The derivative for moving
unit probability from one placement to another is the difference
of their mean negative log group probabilities over orientations.
Both readouts at A and B have surprisal $\ln40$ in every
orientation, and placement 21 has surprisal $\ln(40/d_o)$.
No physical entropy or geometric assumption enters this calculation.

Thus retaining all additional deterministic distinctions in the
deposited 40 histories cannot repair the positive-energy sign
test. Even completely revealing the three remaining positions at
each radius can raise that second derivative only to zero. This
extends the recorded-entropy restriction to all refinements of
that finite alphabet. It does not apply to a genuinely new
conditional outcome with more than one possible answer on an
otherwise identical preparation. The calibrated hand probabilities
already illustrate such an extension. They use a richer outcome
space than the forty jointly matched archived histories.

For a proposed stochastic interior reader $Z$ that refines a
specified shell reader $X$ on the same physical region and
reference, the classical derivative left to establish is
$\delta H(Z|X)$, since $H(X,Z)=H(X)+H(Z|X)$. If its alphabet
is the stipulated quantum regional algebra, the appropriate
conditional quantum contribution must be used in place of this
classical formula. The team has an explicit separating combination
of three regional comparisons: in the patch its normal is
approximately $(0.81098532,0.35379725,1)$, applied to 9→5 at
.58, 5→21 at .40 and 5→21 at .58. It annihilates the two
declared clock-score columns and any combination of them. The
calibrated sign-inclusive entropy gives approximately $-0.69430536$
nats in this combination. If all other weighed sources have
nonnegative projections, an additional conditional entropy must
give at least $+0.69430536$ nats in this very same combination,
apart from the stated calibration errors. This is a specific
observable target for a missing interior term. A new source term
would instead be a different physical hypothesis about the work
measured by the same observers.

## 2a · A reference with actual local fluctuations

A reference concentrating all probability on a zero-deviation
class has zero initial probability for an incident class. A
variation creating that class with probability $\epsilon$ gives
a leading entropy term $-\epsilon\ln\epsilon$ and no finite
right derivative at zero. The full-support reference assumed by
the finite entropy first law therefore requires accessible
fluctuating outcomes, not a strictly zero initial probability
for every defect event. Also, at global all-single consent Latch
has no active write that would produce the earlier field apparatus
readings. The ordinary histories provide a better local control.

Read the six [ordinary L1 925–930 archives](fresh.json.gz), with
74 active writes and their delivered local records. At the incoming
cut require that every home inside the chosen region records one
unit, and that none has previously recorded a strict repair.
This eligibility condition is defined from the incoming cut;
the subsequent local changes and closing readings are then tested.
Each home's local incoming and outgoing load digits give the
comparison. Count a local hand read when its recorded sign is
nonzero. Keep the same active-write reference interval of
$\pi/(6\ln3)$ on each observer's own clock.

| Selected homes | Eligible writes | All single at close | All words 40 | Actual local load change | Local hand read |
|---|---:|---:|---:|---:|---:|
| 4,8,11,12 | 34 | 27 | 19 | 11 | 8 |
| 0,4,8,11,12,16 | 16 | 12 | 8 | 6 | 4 |

No eligible write has a strict repair at the selected homes.
On ordinary L1 202612925, write 8, all six start and finish
single. Home 11 records visits 10,8,9 with words 28,10,12
and a closing plus. At outside home 10 its reciprocal word is
12; at outside home 9 the reciprocal word is 28. These
observations identify a vacancy entering and leaving the region
with no residual strict witness. They demonstrate an actual
transient fluctuation between two quiet local cuts with the
native field and detector apparatus active. Even the four-home
reference conditioned on the quiet incoming cut exits that
class on seven of the acquired writes, and the six-home cut
does so on four. A probability reference concentrated on this
class is therefore not preserved by these local continuations.
An open-region invariant reference that includes fluctuations
would require its measured boundary conditions and comparison
clocks. These correlated archives do not establish stationary
weights or complete tomographic support.

### Exact conditional outcome weights on 925's quiet opening

The [quiet-reference reader](quiet_reference.py) checks the actual
appointment DAG on write 8 at 202612925. The full order was chosen
before fresh offer errors. Trace ancestors along each of the two
participants' ordered encounters, marking an ancestor whenever
one of its homes is in the six-home region. At every boundary
contact the exterior incoming home has an empty set of marked
ancestors. Thus replacing the fresh regional offer orientations
cannot change any entering boundary load of this write, and the
fresh regional orientations are independent fair choices after
conditioning on the measured exterior inputs and prior order.
The six exterior inputs each occur once. This is an operational
conditional reference on actual ordinary records; its construction
does not use the target gravitational response.

The following table gives the complete ordered list of region-touching
contacts, respecting each home's own appointments. Unmentioned
outside inputs are single; only 10 brings a vacancy. The exterior
inputs are certified by the reciprocal words of the recorded homes.

| Order | Homes | Comparison |
|---:|---|---|
| 1 | 4–7 | Exterior single |
| 2 | 10–11 | Exterior vacancy |
| 3 | 12–15 | Exterior single |
| 4 | 12–16 | Interior |
| 5 | 8–12 | Interior |
| 6 | 8–11 | Interior |
| 7 | 4–8 | Interior |
| 8 | 0–4 | Interior |
| 9 | 9–11 | Exterior single |
| 10 | 16–19 | Exterior single |
| 11 | 0–16 | Interior |
| 12 | 0–3 | Exterior single |

There is just one incoming vacancy and no double. Whenever that
vacancy meets a single the fair split selects either participant
with probability $1/2$. An all-single encounter has no transfer.
The potential vacancy paths can be counted exactly from the
ordered encounters. With probability $1/2$ it never enters from
10. Conditional on entering 11 it stays there on 8–11 or passes
to 8 with equal probability. A vacancy remaining at 11 exits to
9 with probability $1/2$ at their later encounter. On the other
branch it can pass 8→4→0→16, staying at each fair split with
probability $1/2$. If still at 0, its final contact can send it
out to 3. No subsequent exterior input depends on an earlier
exit, as established by the DAG check. The exact regional closing
probabilities are therefore

| Closing regional load record | Probability |
|---|---:|
| Every home single | 41/64 |
| Vacancy at 11 | 8/64 |
| Vacancy at 8 | 8/64 |
| Vacancy at 4 | 4/64 |
| Vacancy at 16 | 2/64 |
| Vacancy at 0 | 1/64 |
| Vacancy at 12 | 0 |

The exterior no-entry/exit labels have probabilities 1/2 at 10,
1/8 at 9, 1/64 at 3. The observed reciprocal route through 11
from 10 to 9 is one of the latter 1/8 paths. This supplies an
exact faithful reference on the six *reachable* closing-record
outcomes: all single and the five allowed local vacancy positions.
It is transient. A perturbation introducing a vacancy at 12 has
zero weight in this reference and needs an extended comparison.

The closing-record modular score has a definite gap between
an all-single outcome and vacancy $i$, $\ln(41/n_i)$ with
$n_i=8,8,4,2,1$ for $i=11,8,4,16,0$. The supplied geometry
places 8 at the centre and 11 at a nonzero angular range;
nevertheless their scores are equal. Homes 0 and 16 have the
same supplied angle but their surprisal differs by $\ln 2$.
This proves a constraint on any assignment of a fixed positive
load energy times a usual isotropic ball weight to these modular
scores, if the corresponding placement-reweighting tangents
are physically admitted. The score differences alone are
incompatible with that assignment even before measuring area.
They are naturally explained here by the conditional ordered
boundary transport, which is independently read. The quiet local
reference is operationally meaningful without a stationary
vacuum interpretation. For a physical equilibrium reference the
boundary and clock calibration must make the appropriate
fluctuation distribution invariant. Test those comparisons
before identifying this transient conditional distribution with
the modular reference of a proper ball.

The receipt SHA-256 is
`a560b16d9d3fa9277b31e6e08333a0bd59660866e7e8f9674e5f8008fa725db0`.
The tape SHA-256 is
`128f053accb32d386de103886220e079c847b87834493133cb41446adb4fa4e3`.
No additional settlements were run.

Reproduce the exact finite branching check from the RER root:

~~~sh
.venv/bin/python -m model.candidate_laws.unison_latch.light.reciprocal.quiet_reference
~~~

## Decision

Before modifying the repair law, identify an admitted finite band
or regional record algebra whose modular pairing is determined by
the calibrated local outcomes on a physically surveyed region.
If the full algebra is unnecessary for the target, verify the
smaller factorization criterion. If a missing conditional entropy
is needed, predict its contribution on the three existing
regional variations, and identify the measurements that can
resolve it. Retain the independently conserved source terms and
the same clock and region. The gravity theorem's clock or motion
prediction will follow on the domain where its remaining area
and source premises close.
