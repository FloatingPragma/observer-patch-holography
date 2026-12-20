# Which interval is longer if the reader cannot count reports?

A station gives the reader two impulse measurements and a mean force
for each of two intervals. Can the reader tell which has the larger
response per unit mean force? Use the same Spindle and Loom
settlements as the [station comparison](PLAN.md) and count their
shared field once. The final law has not been found.

This additional test uses the same fixed panel. Its design follows
the start of the settlements and precedes scoring the panel.

## 1 · Substrate

Use both orders and the equal intervals from each comparison.
Keep the eligible homes and the four disjoint boundaries. Keep
the intervals in local chronological order. Within each set give
the inference routine only the six measured contact vectors per
home and the covariance of **one** loop reading. Omit the interval
lengths, positions, individual reports, active hand data, reconstructed
forces, seeds and timing labels. The station uses a count to form
a mean. The reader receives just that mean. A test of the meter
itself must allow for the difference between average and total.

## 2a · Observer measurements

Use each electric instrument in turn to choose a signed axis. Use the
fixed contact, the selected contact and the bisector of the two impulse
vectors. Reverse both meter signs together as in the main comparison.
Divide each held impulse by the standard deviation of its own error.
Divide each projected mean force by the standard deviation of a
single projected loop reading. This only bounds the force noise.
The reader may assume any variance up to that bound. The calibration
must be the same on the two intervals in each pair.

Let r be the ratio of the first response to the second. For each
pair let x and y be the held impulse and mean force vectors after
scaling. Allow any underlying mean forces and a different common
conversion per pair. Under the proposed ratio their means a and b
satisfy a₁ b₂ = r a₂ b₁. Form

    J y = (y₂, -r y₁) / max(1, r)
    u = (sqrt(1 + 4 t²) - 1) / 4
    E = (1 + 2 u) exp(t xᵀ J y - u (‖x‖² + ‖J y‖²)).

For each sign of t and magnitudes 1/256 through 1 in powers of two,
multiply E over independent pairs. Average the 18 products. Reject at
10000. Use the [derivation](CLOCK.md) to enclose all nonnegative r,
including both limits. No target length enters this inference.
Measure each panel separately under the two placements and the
equal control. Six sets and six instrument choices give 36 covers
with a nominal union risk of 0.0036. Do not select by outcomes.

Decode which interval has the greater exposure only if the entire
nonempty cover is on one side of unity. Score against the withheld
orders and ratios after inversion. Expect no direction on the equal
control. An empty set refutes the common ratio model at this
resolution. An unbounded or disconnected set is a valid result.

## 2b · Shared geometry

The reading measures the relative response of a calibrated meter.
The surface law with equal contributions per local report predicts
one such ratio. Test its specific prediction after decoding. A clock
calibration, the speed of a signal and the identification of a
physical range are distinct requirements.
