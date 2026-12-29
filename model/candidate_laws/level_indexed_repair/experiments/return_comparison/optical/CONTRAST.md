# A delay comparison on the same three side paths

The [launch forecast](PLAN.md) is already fixed. A smoke run on
all eight side contacts gave a receiver with two receipts on
direct, return and replacement. The following comparison uses
the expected ties, including the predicted all-eight return.
It was derived during acquisition. It is not a new independent
trial.

Use a subset of the four positions on each arm. Number them 1
through 4 from J. In the table 123 means the first three together.
The science base includes the last side path only in the direct
comparison.

| Launch | Science base | Science extension | Reference base | Reference extension |
| --- | --- | --- | --- | --- |
| Direct | 4 | 1234 | empty | 123 |
| Return | empty | 123 | empty | 123 |

Use the same reference on both. All four races should tie by
the receiving-priority test. That compares the **increment**
from adding the same three side paths to the science guide,
with two different launch histories. A fixed extra delay at J
or X in the return arm drops out.

## What the four readings would imply with calibrated errors

Let U be the extra time for the three reference detours and
let A and B be the extra science times for direct and return.
Assume a common positive time unit in each comparison and
the same U in that unit, with all changes of gain, reference,
launch and detector already included in the error. A tie must
bound the difference of the two relevant arrival times by ε.
A turn in the order of two receipts does not set ε in physical
time. Subtract the base comparison from the extended one
within each launch. Then

$$
|A-U| ≤ 2ε, \qquad |B-U| ≤ 2ε, \qquad |B-A| ≤ 4ε.
$$

These bounds use no division by the total time from J, no
common epoch and no assumption that the three detours cost
the same. A change to the launch cost between base and extension
must be bounded. In particular, if the fourth loop behaves
differently after passage through the other three, include
that change in the error for a claim about the three alone.

If U > 2ε, then B/A lies between (U−2ε)/(U+2ε) and its
reciprocal. Both endpoints are attained by opposite errors
at the two ties on each arm. For a speed comparison the
extensions must add an equal independently known distance
with the same carrier at its respective free speed and known
or bounded turning and response costs. Only then can B/A
serve as R in the [return mass formula](../../particle_identification/joint/pair_line/return_scan/speed/README.md).

For example, at an independently measured energy fraction
f = 1/3, a projectile with rest energy E/4 predicts
R = √(15/7). A measured upper limit below this would exclude
it. This requires

$$
ε/U < (\sqrt{15}-\sqrt{7}) / (2(\sqrt{15}+\sqrt{7})).
$$

This is a requirement on an instrument. Neither f nor a bound
on ε/U is supplied by the paid order. Equal guide counts can
also result from loss of projectile information at the junction.
