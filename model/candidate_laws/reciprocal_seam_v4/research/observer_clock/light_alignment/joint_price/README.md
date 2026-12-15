# How much does it cost to let one charge move?

**1207 can activate its first charged contact for .008269986
radians per matched count. At 1197 the corresponding price
is .009064043.** Both measurements use the same held pair
as the reference. A work register can pay either price.
The joint price differs from their sum even after a
correction based on the separately observed charge positions.

There is also a limit on the interpretation. At these
contacts a state with the lowest price cannot support
two anticommuting turns at unchanged energy. The experiment
weighs a change in how a charge can move in a particular
apparatus. The rest mass of a free electron remains open.

[Design](PLAN.md) · [Initial predictions](PREDICTIONS.md) ·
[Energy and error bounds](SPECTRUM.md) · [Source and clocks](SUPPLY.md) ·
[Tests](test_joint_price.py) · [Scalar proofs](Price.lean)

## What do the receivers do?

Use the [two contacts of the depth comparison](../depth/README.md)
on Level 4 of `20261203-electric-seams-v1`, seed 2026120113,
manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
The wiring is from the registered release. The experiments
are new calculations on that chart. Start with the
[separate source](../pair_source/README.md) in its lower
and dual sector, charge −3 at 1207 and +3 at 1197 in
thirds, zero elsewhere. The connector runs through 1205
and 1194. The only possible moves are to 1204 on the left
and 1189 on the right, with full reciprocal electric writes.
The other charge stays at its root during a single test.

Use the [common action](../../../../openwave/local_energy/COMMON.md)
on all 1677 oscillators, allowing the selected contact or
contacts throughout a dwell. This is a separate proposal
with a supplied coherent source, the continuous field,
a choice of principal frequencies and booked address
controls. Use the electric and exchange units χ = 1/108
and g = π/4 under the [shared calibration](../../../../openwave/local_energy/SCALE.md).
Each observer counts all continuing comparisons from
release, including waits. The comparison assumes matched
durations and stable references. No mass, target mass ratio
or conversion to laboratory time enters.

A register first loads both held charges from the blank.
On fresh copies load the active charges directly, or
activate the chosen contacts after loading the held pair.
The [two path memories](SUPPLY.md) give a separate clock
test that needs no energy meter on the charges. The
readings below are computed enclosures for simulated
records under those instrument assumptions.

| Enabled contacts | Register debit from blank | Increment from held pair | Increment by fresh path clocks |
| --- | ---: | ---: | ---: |
| Neither | .1197024978–.1197024983 | 0 | 0 |
| Left | .1279724843–.1279724848 | .0082699862–.0082699867 | .0082699859–.0082699869 |
| Right | .1287665404–.1287665409 | .0090640423–.0090640428 | .0090640420–.0090640431 |
| Both | .1373923288–.1373923299 | .0176898307–.0176898317 | .0176898301–.0176898323 |

Each row admits payment by either route within the stated
resolution. A direct load into the ground line can reject
an attempt. The unsuccessful register keeps its credit.
The [supplier](supplier.py) requires a collective energy
comparison across the chart. The clock calculation gives
synthetic count ranges, with the noise assumptions and
trial counts stated in [the protocol](SUPPLY.md).

## Which prediction failed?

Adding the two individual line prices and subtracting the
held pair predicts .1370365271. The first joint calculation
also tested a correction. Multiply the separately measured
tip frequencies by twice χ times the inner product of the
two static gradient writes. Add this to the sum. The two
frequencies specify the mean interaction for a product of
the separately prepared positions. The prediction still
allows no change in either marginal or in the transverse
field contribution.

The original 5 × 10⁻⁷ allowance leaves the corrected
prediction tied. After refining the individual states and
propagating their errors, the prediction lies between
.1373925055 and .1373925468. The joint price is lower by
more than 1.75 × 10⁻⁷. The [calculation](reading.py) retains
all four charge positions and their common field throughout.

For a separate control give each charge its own transverse
field while keeping all four static prices and both individual
contacts unchanged. Subtract this control price from the
shared price. The interval is +8.72 to +9.64 in units
of 10⁻⁹. At g = π/8 the interval is −23.77 to −11.66
in the same units. The changed exchange retains the charge
alphabet, routing, symmetries and field calibration. The
sign reversal is a calculation on the two proposals.
It requires the stated precision. A further joint controller
phase could imitate a shift in the clock test alone.

## Does the selected charge move?

After a successful activation from the held pair, mark
whether the charge is still at its root. Keep counting
every successful activation, giving zero to the following
joint events on a missed mark. At each contact, the
probability of a root mark followed by a tip at count
two exceeds .406. On separate trials the probability
of a root mark followed by a root at four exceeds .339.
If the charge were parked the first rate would vanish.
At half exchange the corresponding lower bounds are .337
at four and .071 at eight. These are bounds under the
common action. The mark can supply energy. The charge
is free to move only on its one link.

For the proof write w for the squared overlap lower bound
of the local equal-amplitude launch with the ground line,
and p for the measured root probability there. Project
both preparations onto the marked root. The conditional
ground preparation has trace distance at most
√((1−w)/p) from the sharp root with held vacuum. Indeed
its component orthogonal to that root is already
orthogonal to the entire equal-amplitude launch.
The [residual calculation](SPECTRUM.md) bounds p by the
trial probability plus or minus its angle allowance.

Compare the sharp release with a pure swap rotation
times the free root field. Only its tip part contributes
to the difference between generators. Write a for the
full mode displacement and d for the difference between
the two static prices. The squared norm of the generator
difference on a tip with held vacuum is

    β² = (d + Σ θ |a|²)² + Σ θ² |a|².

Integrating the norm of the difference on the reference
evolution costs at most β ∫ |sin(gs)| ds. At π/(2g) and
π/g the reference returns a certain answer. The failure
probabilities are bounded by (β/g)² and (2β/g)². Deduct
these and the trace distance above from one, then multiply
by the lower bound on p. The code uses the same lower
bound in the denominator of the trace distance.

## Can this line carry the turn sign?

Test the [two orders of spatial half turns](../../../turning_scale/TURNS.md)
on one stationary line. Assume unitary turns on the
declared sector with the apparatus restored, and measure
each turn's energy change separately. The [second price
bound](SPECTRUM.md) gives a unique bottom line with a gap
at least .04054 for each single contact at π/4. Let A and
B be the proposed turns, and let a,b be their probabilities
of leaving that line on a sharp ground input. The mean
increments are at least the gap times a and b.

Project the two orders back onto the ground ray. The
contribution staying in the line is the same product of
complex amplitudes in both orders. Its magnitude is
√((1−a)(1−b)). A contribution through all other lines
has magnitude at most √(ab) by Cauchy–Schwarz and
unitarity. A dark sum port thus requires a+b ≥ 1.
The [scalar inequality](Price.lean) gives a combined
work floor of one gap. The two-level control
A = (Z+X)/√2, B = (Z−X)/√2 attains the floor. A dark
port alone can therefore signal an excursion outside
the lowest line.

This excludes energy-preserving anticommuting turns
on this nondegenerate line. A second unresolved label,
a different charged sector or a rotating apparatus can
change the result. A link fixed by a trap can also break
a spatial symmetry. The test establishes neither a
spatial spin nor the exchange of two identical charges.
The dual has the opposite charge. Adding opposite scalar
prices to lower and dual cancels on every pair trial,
including creation. The individual activation cannot
resolve such a price.

The [two incident faces](TURNS.md) give the same dark
sign with no spin. They fail the separate work test.
The uniqueness argument extends to connected scalar
position graphs with phase-free translations. A two-state
transport control passes the price and sign comparisons
and leaves a stored label tied on those readings.
The [delayed receiver test](../carrier_test/README.md)
asks for local answers on separate registers during
the release and bounds how strongly the charge operation
must couple to them.

## Replay

From the repository root in a POSIX shell

```sh
export OPENBLAS_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.research.observer_clock.light_alignment.joint_price
python -B -W error -m "$m.reading" --raw
python -B -W error -m pytest -q -p no:cacheprovider --pyargs "$m"
```
