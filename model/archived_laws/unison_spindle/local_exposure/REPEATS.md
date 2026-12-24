# Do stations need the same calibration?

On the first 128 Level 2 settings an exploratory calculation
recovered the order when each station kept its own calibration
across preparations. Test that result on a fresh panel. Use
the reference Unison Spindle and matched Unison Loom control.
The final law has not been found.

## 1 · Substrate

Use 96 paired settings on Level 2 with seeds 18500093 to 18595093
by 1000. Require consent, byte replay and delivery to homes 0
and 319 as in the [original protocol](PLAN.md). Count the shared
field once. Use the same disjoint stations, eligibility rule,
guard and six placements. Keep all failures. A shorter history
can qualify for only the smaller design. No replacements.

## 2a · Observer measurements

**Prediction.** Give the reader just the two electric impulses
and the mean loop force on each interval and the error calibration
of a single reading. Even if each home has its own arbitrary
gain, the reader will identify the larger exposure for both
orders of the 4 and 16 design. Test the 2 and 8 design as well.
Repeat both at equal lengths. Count an undecided unequal comparison
as a miss. Keep the two electric assignments separate.

Use the selecting electric impulse on each interval as the
direction of projection on that interval. Normalize it to a
unit vector, using the first contact on zero. This permits
different directions within a pair. It requires a scalar
conversion for all three contacts. Test a second procedure
using the [bisector](DESIGN.md) and its two signs to keep the
same axis across the intervals.

Sum projected held impulses and mean forces at the same home
across eligible preparations. The unknown gain must be stable
within the group, for the two intervals and across its members.
Also allow a separate gain per preparation shared across homes
instead. As controls use one group overall and one group per
pair. Apply each grouping separately.

For a group of $m$ pairs divide both summed impulses by
$\sqrt{6m}$. Divide both summed forces by the square root of
the larger of the two sums of projected single-reading
variances. Apply the [hidden ratio inversion](CLOCK.md) across
the groups in chronological order. Keep the same 18 factors
and both limits. No count, mean noise level, hand, setting
identifier or prediction from field dynamics enters the test.
Grouping requires the station or repeat membership. The
instrument that forms each mean still uses its own count.

Return a direction only for a nonempty cover entirely to one
side of unity. Score against the concealed order and ratio.
An equal control should retain one. An empty set rejects
the comparison model. Four groupings, two directions, two
assignments and six placements give 96 inversions at nominal
risk 0.0001 each. The union bound is 0.0096 under the
specified conditional detector laws. Also report the development
results separately, including the selected and fixed contacts
tested there.

## 2b · Shared geometry

Agreement of the receivers gives a common comparison on these
delivered histories. The instrument tests the response per
mean force. Distinguish an unrestricted gain on each pair
from a stable gain at one station. One contribution per
report remains a competing explanation. Neither proper
time nor a shared geometry is supplied by the grouping.
