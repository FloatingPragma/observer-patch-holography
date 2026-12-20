# Which signal can the clocks time?

**2a · Observer measurements.** This comparison runs Unison
Spindle on the 320 homes of Level 2. Unison Loom supplies
a control with a different free turn. The two laws deliver
the same field and transfer records on these preparations.
The final law has not been found.

[Opening and return plan](PLAN.md) · [Single reports](ONSET_PLAN.md)
· [Survey](survey.py) · [Tests](compare.py) · [Timing](onset.py)

## What changes at the launch?

Each contact compares two openings. The sign of their
difference resolves an odd split. With an even total the
two allocations coincide. Work down the appointment list.
Flipping any chosen subset of eligible signs changes no
other eligibility, either end's load or the subsequent
transactions. Later comparisons take differences about a
common electric reading. At the same fresh errors their
signs and the stop agree too. The initial link rotations
still depend on the signed first differences.

Keep all differences outside the chosen subset, the absolute
differences inside it and their relative signs. The remaining
common sign is fair under the independent symmetric calibration.
The [opening check](../field_forecast/signs.py) verifies the
transactions under both legal schedules. The two prospective
forecasts come in canonical order by the first eligible sign.
Swapping the actual orientation leaves the pair of forecasts
identical. On an earlier recording the [test](test_return.py)
also removes the remaining reports, outcome meters, final
loads and length information.

For the blind comparison, use only those two openings of
the experiment and the first transactions. After those
transactions the predictor continues at fixed appointments.
At a later appointment the two equally probable assignments
put half the incoming sum at each end in expectation. This
map is linear, so iterating the averages gives the mean
loads in a process continued without checking for settlement.
Using them in the nonlinear interaction is a forecast.
It need not equal the mean response, especially under
selection for continuing activity. The blind test requires
only exchangeability under the null. The sign cannot affect
that selection under the stated comparison law.

## What does an electric circuit remove?

Let C give the signed contacts of the observed circuits and
B the home by contact incidence matrix. The closed paths
satisfy BCᵀ = 0. For a positive Cholesky factor LLᵀ = CCᵀ
on the selected subset, Q = L⁻¹C has orthonormal rows and
QBᵀ = 0. Thus even a changing scalar at every home contributes
zero to the reading Qe through its differences on contacts.
A fixed offset at each contact cancels in a time difference
or a time-centred inner product. The single-report blind tests
use index zero as the reference. The early controls in the
main plan use one uncentred measurement, with any fixed
offset independent of the hidden sign.

Independent opening errors have variance six. Under the
[detector law](https://github.com/muellerberndt/large-defect-collider/blob/5e1371f8276a9b01989c3dbc855c178da660f31d/docs/kernel/loom.js#L167-L216)
the average is independent of the difference and has
variance three. The following opening average and preceding
close measure the same central electric value with independent
errors. Their mean has variance 3/2. Projection by Q preserves
this scalar covariance. Each real loop component has variance
three. Condition on opening differences and transactions for
the disclosed tests. Under these assumptions the residual
errors are independent Gaussian within each test. A replay
and a duplicate delivery add no new sample. The probability
claims concern the instrument calibration. They give no proof
of independence for a finite pseudorandom generator.

## 1 · What is removed at a distance?

The [interaction](../../unison_loom/reader.py) updates the
electric register before advancing the links. A circuit of
size m contributes the oriented loop derivative with weight
6/m. The update multiplies it by −1/3. Subtracting the common
trace from the five levels leaves the imaginary triplet
trace g = (2 Im A − 3 Im B)/5. Each oriented contact thus
receives −2g/m with its sign in C. The central generator Y
has unit imaginary triplet trace and commutes with the block
transport. Adding a scalar times Y changes that central
component by precisely the scalar.

Compute the sensitive part of this kick using the half
difference between predictions on both orientations. Remove
it or move it one report later as in the [plan](PLAN.md).
These prescribed central changes have zero divergence
by BCᵀ = 0. Recompute the subsequent response. This includes
nonlinear feedback. The original transmissions and the entire
detector record are kept. These are comparison predictions
conditioned on the drive. The experiment has no independent
switch that requests a reply at a distant station.

The [independent calculation](test_return.py) uses the
alternate ring traversal and spectral matrix update to
check both changed predictions on an earlier history.
It constructs the changes contact by contact.

## Which indices could change?

Use the larger endpoint distance from the launch for an
outgoing change. At the first report only launch links can
differ. A new difference can reach contacts on the same
ring, so the distance increases by at most one per report.
This is the [forward bound](../field_forecast/Forecast.lean).
A loop at distance d needs index at least d. A close on
its boundary can depend on the neighbouring ring one step
closer and needs at least d−1.

On the return use the smaller endpoint distance from the
distant group. The first possible correction is at index d
on a contact with distance zero. At each later report a
difference in the close or outgoing link requires another
injection or an earlier difference on a shared ring.
Induction gives index at least d plus the smaller distance.
Every contact of a sending ring has smaller distance at
least d−1. A sending loop reads incoming links one report
later. Hence the lower bounds 2d−1 for a close and 2d for
a loop. [Lean](Path.lean) checks this implication given the
stated locality, injection and placement hypotheses. The
reader also checks the early predictions numerically.

## How strong is the evidence at the sender?

Subtract time means separately for each component. For each
start project the nominal prediction p off the alternative n
and, on the return, also off the delayed prediction. With w
the residual, any linear combination of those alternatives
has zero projection along w. Remove a direction if its
length is at most 10⁻¹¹ times the length before projection.
For independent errors of variance σ², the pooled inner
product with the measurements has variance σ²Σ‖w‖². The
mean is zero under the alternatives and Σ‖w‖² under the
nominal prediction. The uncentred squared error also checks
the nominal calibration, including the zero point.

The supplement uses the change from index zero at each
report separately. It removes only the direction of the
comparison change n(t)−n(0), including on the return.
The two original errors give variance 2σ² per component.
For the ideal comparison give the reader the two complete
conditional mean vectors through that index. The optimal
equal-prior decision at known variance projects onto their
difference and splits at the midpoint. This gives the
accuracy in the [supplement](ONSET_PLAN.md). It can exploit
the supplied interaction and all starts. It bounds detection
for those two specified predictions on those instruments.

## 2b · What does the centroid measure?

For increment template aₜ = Δ(p−n)ₜ, sum qₜ = aₜ·Δ(y−n)ₜ
over starts. In the nominal model its expectation is the
sum of squared increments of the template. The centroid of
that response energy can move when the window changes.

For A = Σqₜ and B = Σtqₜ, call the two variances V and U
and the covariance C. The coefficient on the original
error at t in A is aₜ−aₜ₊₁ with absent terms set to zero.
Use taₜ in place of aₜ for B. Inner products of these
coefficients times the detector variance give V, C and U.
The [test](test_return.py) perturbs every original detector
separately on a small example to check this covariance.

For a proposed centroid b, invert the normal test using

    (B − bA)² ≤ z² (U − 2bC + b²V).

Here z is the upper 0.00025 standard normal quantile.
Keep the entire solution, including disjoint rays. A positive
denominator needs its own test. [Lean](Path.lean) checks
the expansion and the shared middle error identity.

The [hand comparison](../field_forecast/CLOCK_PLAN.md)
uses the same station labels and independent binary outcomes.
The reference for an equivalent count is one calibrated free
advance on that law. For positive centroid and rate intervals,
multiply lower endpoints together and upper endpoints together.
This covers both readings on their joint event even when
the tests share records. The grouping assumes one constant
rate multiplier for each group. It leaves absolute proper time,
the duration of an individual trip and the physical scale open.

## Can the field supply a second comparison?

For the [impulse test](GAIN_PLAN.md) use the
[coherent orientation](../../unison_loom/sweep.py) of the
circuits. An independent example with unequal rates caught
an ambiguity in the plan before scoring. The circuit rows
as reported start at the least home and step toward the
lesser neighbour. They can traverse a shared edge in the
same direction. In that convention merely subtracting
the arithmetic mean does not make the equation for U
solvable. The attempted projection failed its identity check.

Fix the orientation at corner zero. Orient neighbours so
their shared contacts cancel and verify closure everywhere.
Reverse g with its circuit, leaving each product of g and
its contact signs unchanged. Use these coherent C and g
in the impulse plan. The zero sum of each row of V now
removes the unique constant direction on the connected
corner graph. The [instrument](gain.py) converts its final
weights back to the reporting orientations. It checks both
matrix identities on every start. The earlier forecasts and
kick tests use each circuit in its original orientation.

The [independent test](test_gain.py) constructs increments
one circuit at a time with three unequal gains. It adds
arbitrary forces outside the groups, fixed detector offsets
and a changing scalar at every home. It also checks the
appointment order against the second copy of each transfer.
Using the slots of one preparation on another distorted
the earlier pilot. The order must come from each booking.

## Why does the interaction test allow three correct votes in four?

Use the separate [two-choice comparison](CROSS_PLAN.md).
Each admitted history determines a set of four possible
assignments. One bit A reverses the eligible opening signs
together. The other B exchanges an odd allocation with
its alternative and compensates on the next visit. The
[reader](interaction.py) recovers both allocations under
both legal schedules. It checks the later loads, the two
stop decisions and every other transfer. It runs the
selection again on both versions. If an assignment fails
to return the same marked event, discard that comparison.
Changing A leaves every transfer and the choice of B intact.
Consequently the four assignments map back to the same set.
The [test](test_interaction.py) also checks an earlier case
by recomputing the full transaction history four times.

Conditional on the set, each assignment has probability
1/4 under the calibrated opening differences. The predictions
use the two alternative transfer histories and two initial
launches. The settings specify a single direction w equal
to the time-centred alternating contrast of those predictions
in canonical sign order, divided by four. Subtract the
additive part of the prediction from each possible reading.
For actual signs a and b the score is ab times the dot
product of w with this residual.

Suppose the mean meter vector is any sum of a background,
an A term and a B term. These vectors can differ between
starts. The four signed score means sum to zero. Pair them
in any order. At least one pair has nonpositive total.
The common symmetric detector error makes its two positive
score probabilities sum to at most one. Even if both other
assignments always win, the probability of a positive vote
is at most 3/4. The zero direction gives a tie. [Lean](Interaction.lean)
checks the cancellation and the bound under the stated
symmetry inequality. A sum of independent votes, each with
probability at most 3/4, has an upper tail bounded by the
binomial tail at 3/4. The code counts one vote per settlement
for each instrument.

This argument allows an incorrect additive part in the
predictions. A nonlinear response anywhere on a shared
route can break additivity. Detecting one does not locate
it at the relay. The remote decision is independent of
the earlier meter readings. A clocked reply would require
further evidence tying that decision to a reception.
