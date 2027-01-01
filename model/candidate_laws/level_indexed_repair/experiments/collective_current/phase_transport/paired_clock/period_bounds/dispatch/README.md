# Which dispatch would narrow the clock comparison?

**Level-indexed repair v0.1 · 2b.** Ask B whether it had passed the midpoint
of its own gap from receipt 27 to receipt 28 when it sent payment nine to U.
A yes would cut the sharp upper limit on B’s period relative to A’s from
11/9 to 15/13. **The signed books do not contain this reading.** They do
record exactly how many receipts each relay crossed.

Use the [four trials](../README.md) on bounded Level 202, rotation one,
decreasing priority, C on. Keep all 85 books per trial, the directed
payment matches and both sets of positive reports. Assume twelve repeating
positive receipt gaps per reader. A and B each retain their gaps across
trials, with separate resets allowed. Other readers may change theirs.

## The measured waits

On mask 28 the first and ninth payments along each leg give these chains.
The numbers count receipts on each reader’s own clock. The letters stand
for B (65155), U (65158), V (65157) and A (65180).

| Payment ordinal | B issues after | U receives, then issues after | V receives, then issues after | A receives |
|---|---|---|---|---|
| 1 | 3 | 1 → 2 | 1 → 2 | 3 |
| 9 | 27 | 25 → 26 | 25 → 26 | 27 |

Both relays cross one complete local gap before forwarding in each chain.
The paths certify causal order. They do not follow an identifiable particle.

## What one extra reading would buy

B’s operations 6 and 54 are its last issues before receipts 4 and 28
respectively. Call an issue late if it occurs in the second half of that
local gap. B would need an independent reading inside the gap to say so.
Counting operations within it cannot locate the midpoint.

| Information available | Sharp open interval for P_B / P_A |
|---|---|
| Existing records | (5/6, 11/9) |
| Operation 6 late | (7/8, 11/9) |
| Operation 54 late | (5/6, 15/13) |
| Both late | (7/8, 15/13) |

An early report at either or both operations leaves the original interval
unchanged. Every interval still includes one. Conversely, a calibration
giving P_B / P_A ≥ 15/13 predicts the ninth dispatch before the midpoint.
This tests one proposed conversion without synchronizing B with A.

## Why the limits are sharp

With unrestricted issue timing, any strict receipt dating extends to the
signed books. Fit each finite block of issues in order after the preceding
receipt and before the earliest of the next local receipt and the matched
deliveries. Every such upper bound lies strictly after the preceding
receipt by construction. Initial blocks can start earlier and terminal
blocks need no next receipt. This also permits every issue to occur early.
The argument uses only the retained contacts and the report constraints
of the four-trial test.

For i = 3 or 27 write Bᵢ and Uᵢ for dates on mask 28. A late dispatch adds
exactly one inequality, 2 Uᵢ₋₂ > Bᵢ + Bᵢ₊₁. It is sufficient because this
issue is last in its block. Place the earlier issues near Bᵢ and the last
issue between the midpoint and the earlier of delivery and the next receipt.

The [replay](dispatch.py) checks two sums of positive differences. With
the first inequality the sum is 8 P_B − 7 P_A. With four copies of the
second it is 30 P_A − 26 P_B. Every phase and reset cancels. The checker
also constructs dates allowing equality at each limiting ratio and strict
dates at equal periods, even keeping C fixed. Scale to P_A = 1 and mix
each limiting assignment with a positive share of the strict one to
obtain every interior ratio. Linear programming found the sums and period
choices. Replay uses only integer and rational arithmetic.

Run `python3 -IBS dispatch.py` here with Python 3.11 or later. It reads
the [train archive](../../circuit_train.json.gz) through the hash-checked
reader. No additional timing data or settlement is used.

## When the same signal timing is required

The [three links and the full comparison](FLIGHT.md) test a common
reciprocal duration. [All 8,436 internal flights](ALL_CONTACTS.md)
give sharp bounds for four proposed clock patterns. The [six-payment
test](WAITING.md) predicts where B must place its ninth dispatch given
a bound on the mean flight duration.

[Two reserved returns and two local switches](RETURNS.md) distinguish the
report after a pair of receipts from the intermediate reading. A
[direct route](OPTICAL.md) bounds missed pointer turns. The
[exterior check](EXTERIOR.md) restores paths through the other journals.

[Registering Y directly with Z](INTAKE.md) tests 32 later reports across
every admissible setting of a proposed clock. Three payments at U and V
rule out extending that clock to every reader.

[Seven earlier codes](MEMORY.md) are necessary and sufficient for a
positive clock of the stated kind on N’s driven intervals. Y and Z
constrain its next reading when two receipts arrive consecutively.

## Which comparisons transfer to the driven laboratory?

On two [balanced walks](paired_tours/README.md), three neighbours predict
N’s next reply and both measured correlations together. Exchanging two
circuits preserves P and Z’s whole operation books while reversing the
duration comparison forced by equal fourteen-receipt windows at N.
[Two finished books](exterior_clock/PAIR.md) including W can recover
their paid positions at each cut.

On the [free service](intake_clock/README.md) four payments reveal an
empty intake that U's local operation count missed. Counting that
opportunity permits one proposed price rule for all 85 readers. In the
[driven comparison](leaf_clock/README.md) W can count every completed
window at N from its own words. Locating each cut also takes information
about the particular run.

## Separating launch, reply and work

* [Complete Level 4](../../../../../common_readings/dispatch/LAUNCH.md) identifies which outgoing payment can set the first qualifying mark. Use the latest mark by intake close for the comparison across priorities.
* [Direct returns on mask 28](intake_clock/ECHO.md) show how timing from an issue changes the inferred delay after subtracting the other reader’s wait.
* [The six job bills](outlet_value/README.md) rule out interpreting either signal as a conserved outlet price with equally valued worker grants.
* [Two job bills predict two returns](work_return/README.md) on separate ordinary releases. [The waiting bounds](work_return/WAITS.md) check one set of clock prices against both probes and every control.
* [Direct inlet rates](inlet_clock/README.md) check payer stamps in full receipt order. A [longer clock test](rate_error/README.md) rules out transferring the short optimum when every receipt gets a date at the original tolerance. [Two nested contacts](rate_error/ENERGY.md) put the clock error and the required energies in one inequality.
