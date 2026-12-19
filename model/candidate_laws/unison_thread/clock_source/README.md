# What electrical cost do the moving clocks sample?

**Observer 0 measures a positive aggregate cost on the same paths used in
the [clock comparison](../passage/RATE.md).** A clock response to this
cost is a separate question. The sign instrument has some sensitivity to
it if the other phases are constrained. A phase fitted separately at
each release could absorb a small response on **all 344 paths**.

[Retrospective plan](PLAN.md) · [Reader](read.py) · [Statistics](measure.py)
· [Results by start](result.json) · [Checks](test_source.py)

## 2a · Two readings on one delivery

Use the [verified deliveries](../passage/PHASE.md) from L3-1563001
and eight L2 starts 1562001–8. At seal, 0 has the same active history
as 1279 or 319. These are copies of one set of measurements. Extract
the first 22 active labels per origin. Read the incoming home on each
write of each selected path, up to and including the release. One
reference interval is $\pi/(6\log 3)$ per origin write. Selection uses
the contact words and appointments. The addresses match the
[earlier list](../passage/calibration.json). The reader opens no hand
outcomes. Everything below is a retrospective check on existing starts.

At the opening let $c_e=\operatorname{Im}\operatorname{tr}_3 E_e$.
Thread's calibrated link calculation predicts this number from the
first pulse differences and prior transfers, including circulation.
In the [action convention](../../unison_loom/ACTION.md) the central
projection of $E_e$ is $c_eY$ with $\|Y\|^2=1/6$. Half its squared
norm gives $c_e^2/12$. Assign half that cost to each endpoint.
Our predicted local exposure on a write at $i$ is

$$
 Q_i=\sum_{e\ni i} c_e^2/24.
$$

The initial field gives zero. The native calculation and a separate
loop derivative and matrix exponential agree on all nine starts.
This is a local central cost, distinct from the longitudinal
[path projection](../passage/WORK.md). The endpoint split, zero,
meter precision and kinetic normalization are supplied. The sum of
sampled costs counts each visit. It is neither a conserved total
energy nor a stress measurement in three dimensions.

The second reading is the opening average $y_e$. In the
[offer law](../../unison_shuttle/law.py) its Gaussian error has
variance three and is independent of the opening contrast. The
contrast selects the winner. The next appointments use a separate
closing meter. Conditioning on the routes, contrast history and
selection therefore leaves the average errors independent under
this apparatus. Zeroing all averages leaves the source template
and sensitivity calculation unchanged.

An edge on a write is measured once. Let $k=1,2$ count its sampled
endpoints, determined before the tick. No incoming hand is reused.
For the $n_k$ different edge readings in a group,

$$
 V_k=\sum y_e^2/3 \sim \chi^2_{n_k}(\Lambda_k), \qquad
 \Lambda_k=\sum c_e^2/3,\qquad Q_{\rm sampled}=\sum_k k\Lambda_k/8.
$$

The table uses $k(V_k-n_k)/8$ per group, with variance
$2(k/8)^2(n_k+2\Lambda_k)$ evaluated at the calibrated prediction.
The last column inverts $\Pr_{\Lambda_k}(V\ge V_k)=0.005$ for a
lower endpoint, using zero when the central upper tail exceeds
0.005. The two endpoints together give at least 99% coverage for
one panel and one analysis under the measurement model. This bound
permits arbitrary actual central means. It gives no site-by-site
resolution. These are separate bounds, with no joint discovery claim.

| Panel | Hand writes | Predicted sum | Meter ± one model SD | Lower bound |
|---|---:|---:|---:|---:|
| L3 | 1,046 | 78.85 | 72.60 ± 12.13 | 38.32 |
| L2 pooled | 2,020 | 160.45 | 164.65 ± 16.83 | 119.55 |
| L3, varying part | 1,046 | 35.89 | 28.63 ± 8.56 | 7.94 |
| L2 pooled, varying part | 2,020 | 68.42 | 78.14 ± 12.03 | 48.30 |

The lower bounds are rounded down. For the last two rows subtract
each edge's mean over sampled writes, separately by start and
multiplicity. Each occupied group on an edge loses one degree of
freedom. In an orthonormal basis for the residuals the same
chi-square formula applies, with projected signal and reduced
degrees of freedom. This removes arbitrary static edge offsets.
Projection can only reduce the target squared norm. The control
still resolves a positive sum. The absolute lower bound is zero
on the first two individual L2 starts. The varying part gives zero
on four individual starts. Pooled L2 measures a sum over eight
separate settlements.

## 2a · Could the clock distinguish a source response?

Write $W=\pi/6$, $G=T+\rho D$ with $\rho=(3+\sqrt5)/2$, $T$ the
triplet tangent projector and $D$ the doublet projector. The
reference step is $\exp(-iWG)$. Differentiate the actual path's
conditional positive probability $p$ with respect to fractional
changes of each of $T,\rho D$ on three settings. Use all writes,
writes with a live move, and the incoming exposure $Q$, respectively.
The seventh column varies the [electrical transport gain](../passage/PHASE.md).
All pulses, routes and cancellations remain fixed. Divide each row
of derivatives by $\sqrt{p(1-p)}$ to get the Bernoulli Fisher design.
Both panels have rank seven. Finite gate differences independently
check all columns.

For a common fractional response $\kappa Q$ add the two source
columns. Its squared norm gives expected local information. With
other coefficients free, remove the projection onto the five other
columns first. For separate responses also allow a free doublet
coefficient when estimating the triplet response. The local scales
below are inverse square roots of the remaining information, in
inverse cost units. They describe sensitivity at the reference law,
without fitting any outcomes.

| Panel | RMS $Q$ | Common, others fixed | Common, others free | Triplet, all others free |
|---|---:|---:|---:|---:|
| L3 | 0.106 | 0.276 | 0.960 | 4.07 |
| L2 pooled | 0.110 | 0.187 | 0.625 | 2.59 |

A free source-dependent central rotation has an exact ambiguity.
Since $Y=i(I/3-5D/6)$,

$$
 e^{\lambda QY}= e^{i\lambda Q/3}\exp(-i\,5\lambda QD/6).
$$

The common phase drops out. A doublet fractional response
$5\lambda/(6W\rho)$ has exactly the same sign probabilities on
any path. Every gate preserves $D$, so even a comparison of the
doublet populations alone cannot separate the terms. As a further
check after the design calculation, all 344 individual source
doublet derivatives are nonzero. A different adjustable phase at
each release then spans every local change in this finite vector
of probabilities. The inverse function theorem gives the same
ambiguity for sufficiently small changes. A shared coefficient or
a phase independent of a fresh setting is a substantive restriction.

## 2b · What would turn this into a clock result?

The [spacetime paper](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
in “What a clock is” requires two compensated fringes with zero
mean deficits for the same random elapsed time
([finite argument](../../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean)).
One probability with two frequencies does not supply these two
readings. The [reference witness](../../../../Lean/ObserverPatchHolography/EinsteinBranch/ReferenceClockInvariant.lean)
can exclude evolution commuting with its reference generator when
its change is resolved. Here a pure central shift also commutes
with $G$, while calibrated pulses can change the triplet reading.

Equal reference units leave [physical durations](../../../../Lean/Geometry/SourceClockRateAlongWorldlines.lean)
open. A test needs a common response that predicts another clock
comparison after controlling electrical shifts. To infer gravitational
attraction one would still need the identification of a physical
source, including pressures, and a relation to clock differences or
free probe readings in an independently tested geometry.

From the repository root run
`python -m model.candidate_laws.unison_thread.clock_source.measure`
and `python -m pytest model/candidate_laws/unison_thread/clock_source/test_source.py`.
