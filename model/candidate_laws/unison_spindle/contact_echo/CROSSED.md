# Can a later launch return first?

Test a specific ordering prediction from the actual [relay
settlements](RELAY.md). The two launches have the same endpoints,
the same appointments and the same relay. If both legs always
preserve the order of the decisions, so must the round trip. This
uses no conversion of reports to seconds.

## Selection

Search the first 192 settled pairs of the relay panel for a
counterexample. This is retrospective. Trace the two unit changes
from reversing an odd decision as in [the contact test](METHOD.md).
At each new home note the first transaction with a changed input.
Require two launch decisions at the same appointment in one home,
both reaching the same appointment in another home at least three
steps away. Both remote totals must be odd. Trace both remote
decisions the same way back to the original appointment. Look for
returns in reverse order. Use reports 1 to 47 counting from zero,
less than 16 reports in appointment order on each leg. Require
both launches before both remote comparisons and both remote
comparisons before both returns. Tracing one change at a time
can give a false match if the two signals need one another.
Check all four choices together.

## Prediction before the controlled runs

Use L2-4286093. Receivers 0 and 319 can compare the reports.
The [input controller](crossed.mjs) uses the complete standalone
Spindle and Loom kernels pinned in [the relay results](relay.json).
At the four listed local comparisons, exchange the two Gaussian
opening draws to realize every choice of which home wins on
an odd total. Keep all other draws in sequence. The settlement,
analogue readings, signs and delivery must run to completion on
each preparation. Reproduce the original setting exactly.

| Pair | Home | Peer | Local slot | Earlier launch | Later launch |
|---|---:|---:|---:|---:|---:|
| Launch | 7 | 6 | first | 22 | 27 |
| Relay | 78 | 66 | third | 37 | 35 |
| Return | 7 | 6 | first | 41 | 38 |

For each column let \(x\) be one if the opening favours 6 at
launch and \(y\) one if it favours 66 at the relay. The
calculation on the original records predicts the pair of
incoming loads in the order home, peer.

* At launch the earlier pair is (2,1) and the later (1,2).
* At the relay the inputs are \((1,1+x)\).
* At return the inputs are \((1,1+x(1-y))\).

The predicted inputs hold separately in every column regardless
of both settings in the other column. Varying a launch must first
change a local transaction at 78 at the listed relay slot. Varying
its reply must first change a transaction at 7 at the listed
return slot on the enabled branch. On the disabled branch all
transactions must agree. Keep the two orders of service and both
deliveries. A discrepancy in any controlled execution defeats
the stated table. This prediction concerns transaction words.
The loop and electric meters can respond at different events.
No run supplies a speed of light by declaration.

## Can an analogue reading reveal a different order?

Freeze this follow-up after the [16 preparations](crossed.json)
and before drawing new detector errors. The previous runs share
noise. Their differences suggest a strong outward signal and a
weak early return. Test that prediction on one record at a time.

Use the [local reader](blind.py) on repeats of the same Level 2
preparation, with independent choices and fresh Gaussian errors
for every loop and close. Keep the two original opening draws
on each comparison, exchanging the specified pairs as above.
Use independent NumPy PCG64 streams [4286093, 919, i] for the
two choices and [4286093, 929, i] for the detector draws. Run
the entire Collider twice on each setting in each law. Compare
both receivers and require exactly the same transaction histories
as in the corresponding controls. Count the shared readings once.

| Repeat i | Choices | Home | Stop before report |
|---|---|---:|---|
| 0 through 63 | Both launches, replies fixed at 00 | 78 | 27 and 35 |
| 64 through 95 | Both replies, launches fixed at 11 | 7 | 38 and 52 |
| 96 through 127 | Both replies, launches fixed at 00 | 7 | 52 |

Fit no parameter on the repeats. Calculate the four mean profiles
from the initial opening differences and the transaction histories
in the calibration runs. Verify their differences against the
paired readings. In the disabled control keep the enabled decoder.
Give it only the 12 loop and three closing readings per local
report, starting at report zero and excluding the stated cut.
Each has variance three in the detector model. Choose the closest
profile in squared distance, resolving ties in binary order.

Predict the first launch alone at the first cut and both
launches at the second, before either changed transaction.
Expect to resolve both replies at the later cut only on the
enabled branch. At each cut score both individual bits and
the exact pair. For a bit independent of the reading, the
probability of a hit is one half. For two independent fair bits
jointly independent of the reading it is one quarter. Use one-sided
binomial tails below 0.0025 on each of 15 tests, a total error
allowance of 0.0375 under the independent draw model. A joint hit
rate alone can reflect just one bit. Require both individual tests
as well to claim information about both.

### Can a shifted field profile explain the order?

An additional comparison fixed during generation, before scoring,
uses only local differences in the 16 calibration runs. Use the
outward window ending before 35 and the enabled reply window
ending before 52. Allow a common background of arbitrary shape,
one constant offset for each meter in each repeat and any mixture
of the three differences from 00 in each repeat. Test shifting
all three differences by one report towards later readings,
padding with zero at the start. Also test the opposite shift.
For shifts towards earlier readings take the extra sample from
the calibration runs. Keep the same cuts on the test readings.

Subtract meter means over time and the mean across repeats from
the unshifted calibration profiles assigned by the two choices.
Project away the span of the three shifted profiles after removing
meter means. Call the remainder R. It sums to zero over repeats,
is orthogonal to the rival and has inner product with the assigned
profiles equal to its squared norm. Divide its inner product
with the fresh readings by the squared norm. The resulting gain
has mean zero under that rival and mean one under the unshifted
calibration. Fresh independent Gaussian errors give standard
deviation √3 divided by the norm. Use two-sided normal intervals
at error 0.0025 per shift and window. Keep a tie if the norm
vanishes. The total allowance including the 15 earlier comparisons
is 0.0475. The projection uses the assignments to score a timing
hypothesis. Its gain is separate from the blind decoder.
