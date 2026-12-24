# How to compare the readings

**2a · Observer measurements.** At each Level 2 Unison Spindle
home, use only its own three contacts and three corner records
for the forecast. Each of the six outer homes has different
contacts and corners from home 0. Loom is the matched control.
The final law has not been found.

## What errors enter the forecast test?

Put a four-report forecast u in row t of an array. Put zero
on every excluded row. In the [plan](PLAN.md) each target r
receives the prediction u B_r. For a single target absorb the
map into u and set B to the identity. For the six incoming
forecasts, sum their mapped rows before doing this. Within
one preparation let

    D_j = u_{j−4} − u_j,
    S_j = sum of u_t over t ≤ j < t+4.

An absent row contributes zero. The electric score uses D on
the opening averages and −S on signed transfers. The loop
score uses S on the impulses. Each original error has one
coefficient, even where windows overlap. For either instrument
let R sum the outer products of u with the measured outcomes
mapped back by B_rᵀ. The reduction of total squared error is

    2 trace(R) − sum of |u B_r|².

The [active rule](https://github.com/muellerberndt/large-defect-collider/blob/5e1371f8276a9b01989c3dbc855c178da660f31d/docs/kernel/loom.js#L167-L216)
draws two independent errors of variance six at each opening.
Their average has variance three and is independent of their
difference in the Gaussian calibration. Condition on all
opening differences, placements, transfers and closing records.
These determine the stop and the local forecast at 0. In
a remote test also condition on the senders' meter errors.
The receiver errors in the outcomes remain independent.
The check that removes linear history uses earlier receiver
closes and gains. It uses no receiver opening sums or loop errors.

For the electric measurement let W = Σ B_r E_r where E_r
selects oriented contacts. For the loop measurement use
W = Σ B_r F_r with F from the plan. Sum first because two
targets can use the same corner. Then the covariance of R
in row order is L ⊗ J with

    J = W Wᵀ,
    L = 3 DᵀD   for electric,
    L = (39/25) SᵀS   for loops.

The loop factor is 3(2²+3²)/5². The variance of the trace
is trace(LJ). For the orientation comparison, replace each
map by its difference from its reflection. The forecast
norm cancels. For the change between early and late windows
the target errors are disjoint under the same conditioning.

Project both axes to the plane in the plan. Whiten both by
their Cholesky factors. Under a zero mean, the four entries
are independent standard normals. Under a mean of rank at
most one, some fixed unit row combination has zero mean.
Its squared norm has two chi-square degrees of freedom and
bounds the smaller squared singular value from above. This
tests a *common* response line. Different one-direction
responses across starts can also give rank two in aggregate.
A factor with lower eigenvalue at most 10⁻¹² of its upper
one gives no rank result.

## 1 · What can carry a reversed sign?

Consider the [sign experiment](SIGNS_PLAN.md). At an appointment
with even total, either choice gives the same two loads.
Induct through the appointment order. Every subset of eligible
flips preserves the entire first list of transactions and the
eligibility set. The reader also checks the reversal of all
eligible signs under both legal schedules. Every later comparison
subtracts the same electric value from both sides in taking
the difference. At fixed fresh errors, all later winners,
transfers and the stop agree. The first opening signs still
affect the rotations used to initialize the links.

Condition on the absolute opening differences, all other
signs and the other instrument draws. Each eligible source
sign is independently fair under the stated calibration.
Under no dependence on these signs, the contribution of
one sign is a fixed coefficient times that sign. Sum all
readings for a sign **before** squaring. For coefficients a,
the product of cosh(λa) is at most exp(λ²Σa²/2). Optimizing
the exponential bound gives the one-sided tail in the plan.
The [two-shell test](SHAPE_PLAN.md) applies this argument
after eliminating one unknown common waveform.

The statistical model uses the declared independent draws
across preparations and meters. A fixed seed replay supplies
no additional draw. The probability bounds describe this
calibration. They do not prove randomness of a finite generator
or exact subtraction in floating point. A comparator tie
stops the test.

## Why an earlier control is possible

Measure distance in the corner graph from the endpoints of
the source contacts. For each contact take the farther of
its two endpoint distances. At report zero only source links
can change, and their distance is zero. At fixed transfers a
change at the next report needs an earlier change on the same
contact or another contact incident on one of its two corners.
The [loop calculation and drift](https://github.com/muellerberndt/large-defect-collider/blob/5e1371f8276a9b01989c3dbc855c178da660f31d/docs/kernel/connection.js#L165-L264)
have precisely this dependence. The distance can increase by
at most one per report.

A loop at distance d needs an input touching that corner.
The closing electric reading uses a gradient from both incident
corners. Requiring **both** to belong to the receiving set
gives the same bound. The following opening average reads
that same electric value with fresh errors. Thus before index
d, the changed sign cannot affect these readings at fixed
errors. This also explains why the sign test includes the
earlier controls even for the electric measurement.

[Lean](Forecast.lean) checks the finite allocation identity,
the induction from locality, the cancellation of interior
electric readings, reflection, and the two algebraic steps
for the common waveform bound. The kernel correspondence
and the probability arguments above are separate. The
[replica test](test_signs.py) reverses the signs on L2-7093
and evaluates the first few responses by an independent
implementation. It supplies no measurements to the study.

**2b · Scope.** All timings here use active report labels
at the named instruments. A shared physical duration and
a radial coordinate need independent evidence.
