# Can a later launch return first?

**Yes for the transaction responses at 7 and 78.** With both
launches enabled, the later comparison reaches 78 first and
returns first. The analogue readings give a different test.
At 78 a calibrated reader identifies both launch choices on
53 of 64 fresh repeats before either local transaction changes.
One of these meters is shared with the launch peer. A stricter
test finds a response on pooled meters away from all changed
transactions. The single remaining meter at 78 is inconclusive.
The early reply test at 7 does not resolve the two choices.

Test a specific ordering prediction from the actual [relay
settlements](RELAY.md). The two launches have the same endpoints,
the same appointments and the same relay. If both legs always
preserve the order of the decisions, so must the round trip. This
uses no conversion of reports to seconds.

## 1 · How the two contacts were chosen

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

### Prediction before the controlled runs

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

## 2a · What the receivers find

**All 16 settings give the predicted pairs and the predicted
first changes.** Both laws settle after 91 reports in every
case. The original setting 1110 reproduces the complete files
of the relay experiment. The [receipts](crossed.json) bind
the two manifests for every setting and the complete transaction
histories. An [independent calculation](test_crossed.py) from
the preparation and scalar pair updates matches all transaction
bytes. These are controls on one selected sphere.

The peer input at 78 gives x by subtracting one. When x is
one, subtract the peer input at 7 from two to get y. When x
is zero the entire transaction history is independent of that
reply choice. There are nine distinct histories. The pulses
and hand can still depend on the comparison.

On the original run, 7 sees the peer bring two at 38 and one
at 41. This identifies the reply choices given the correspondence.
Some comparisons move no load, including the second launch,
the reply at 37 and the return at 41. The intervention table
establishes which comparison can affect which later reading.
The two positive launch choices by themselves do not label
two objects that an observer could follow in flight.

### Can an analogue reading reveal a different order?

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

### Results with fresh detector errors

| What the reader identifies | Before | First bit | Second bit | Both right |
|---|---:|---:|---:|---:|
| Launches at 78 | 27 | 51/64 | 36/64 | 30/64 |
| Launches at 78 | 35 | 59/64 | 58/64 | 53/64 |
| Enabled replies at 7 | 38 | 17/32 | 10/32 | 4/32 |
| Enabled replies at 7 | 52 | 31/32 | 31/32 | 30/32 |
| Disabled replies at 7 | 52 | 21/32 | 12/32 | 9/32 |

At 27 the second launch has yet to affect these readings.
The profiles that differ only by that choice coincide. The
reader resolves the first bit and a joint excess over chance,
which illustrates why a high pair count alone is insufficient.
At 35 it resolves both launch choices individually and jointly.
At 7 the early test misses. By 52 the test succeeds when both
replies are enabled and misses when both are disabled.
[All counts and tails](blind.json)

| Profile | One report earlier | One report later |
|---|---:|---:|
| Launches before 35 at 78 | [0.763, 1.202] | [0.747, 1.184] |
| Replies before 52 at 7 | [0.824, 1.216] | [0.745, 1.143] |

All four gain intervals include one and exclude zero. The
[second reader](blind_check.py) takes the differences directly
from the local calibration readings. It also checks the
[timing results](blind_check.json) against the same manifests,
replays the detector errors separately for audit and recovers
all the vote counts using linear scores. The measured bits come
from a single local prefix in each repeat. Calculating the
templates uses earlier controlled runs of the same preparation.
Other preparations and observers without that calibration
remain untested.

### Does the field reach beyond the changed transfers?

**Corner 16 belongs to both 78 and 6.** A first change in a
local transaction at 78 says little about what the other owners
of its meters have already seen. Repeat the outward comparison
through report 34. Exclude every home where any transaction
word differs across the four calibration settings. There are
60 such homes. Drop a meter if **any** of its owners is excluded.
At 78 only the closing meter shared with 79 survives. Its
readings leave zero response possible for all four contrasts.

Pool each eligible meter once across the sphere, using the
copies delivered to 0 and 319. Extend the exclusion by one
contact at a time. At each step retest four contrasts. Change
the first bit holding the second at zero and then one. Do the
same for the second bit. For settings 00, 01, 10 and 11 the
numbers of repeats are 14, 14, 22 and 14.

| Additional contacts excluded | Corners | Closing meters | First bit with second zero | Contrasts excluding zero |
|---:|---:|---:|---:|---:|
| 0 | 114 | 373 | [0.276, 1.433] | 3 of 4 |
| 1 | 103 | 337 | [0.025, 2.177] | 1 of 4 |
| 2 | 90 | 299 | [−1.227, 3.952] | 0 of 4 |
| 3 | 78 | 264 | [−4.914, 6.544] | 0 of 4 |

Use the paired calibration difference D on these meters.
Project the corresponding difference of fresh group means
onto D and divide by its squared norm. Under independent
detector errors the variance is three times the sum of the
two reciprocal group sizes divided by the squared norm.
Use two-sided normal intervals at error 0.0001 each. Keep
a tie for a vanishing difference. The [20 comparisons](quiet.json)
cost 0.002 together for these fixed regions. This is a
retrospective [overlap audit](quiet.py) of the same readings.
It uses the calibration histories to define the regions.
Contact counts measure the exclusion around the changed
words. They supply no physical distance or speed.

## 2b · Which interpretations of the returns fail?

**The transaction responses overtake one another.** At 7, launch
22 precedes 27, yet return 41 follows 38. At 78 the corresponding
inputs arrive at 37 and 35. No increasing choice of local clock
labels changes either reversal. The composition of two legs and a
wait that each preserve order must preserve order. Even the first
leg alone fails that test for these transaction markers.

With the launches ordered exactly, an uncertainty of radius e
on each arrival permits the order only if twice e covers the
inversion. In the local report coordinates that takes at least
one report at 78 and 1.5 at 7. On **any** additive clock at 7
the longer trip exceeds the shorter by the sum of the two outer
gaps. With period P and fixed contact phase the durations would
be 19P and 11P. A common direct duration plus nonnegative
extra delays would require at least 8P extra on the first trip.
[Order and duration proofs](Crossed.lean) · [Measuring the gaps](INTERVALS.md)

**What if the contact spacings change?** On [ordinary
Spindle](../law.py) the [interaction](../../unison_loom/law.py)
applies one free turn before the three ordered contacts. It
then reads the hand where triggered. The field step uses the
transactions. Give two copies the same inputs and detector draws.
If only the gaps between contacts change, each contact takes
identical inputs by induction. Thus each subsequent reading,
stop and delivery agrees as well. This argument covers precisely
relabelings preserving order, inputs and free turns. Spreading a
turn across noncommuting pulses changes the instrument, as in
the [joint pulse experiment](../joint_port/README.md).

Routing, changing delays and earlier field signals remain viable.
This result rules out using these transaction markers as two
successive direct signals with order preserved. To infer a
distance one still needs a propagation and delay calibration.
A test of gravity would additionally need a source change and
a prediction for independent measured ranges or clock readings.

## Replay

Use the [relay booking](RELAY.md#replay) and the same clean
Collider revision. Commit `d0a715e99` gives the transaction
prediction before running the 16 settings. Commit `d6cb483c8`
fixes the field test before generating the 128 repeats.
Commit `bcc3bf918` adds the shift comparison during generation.
For each follow-up the aggregate SHA-256 takes the raw bytes
of each manifest digest in repeat order, Spindle then Loom.
The [controller](crossed.mjs) routes input draws in an isolated
process. It uses the two schedules in the unmodified Collider
kernel, compares both deliveries and checks a full second
execution byte for byte. The changed inputs require their own
replay. A run with the original seed alone produces only 1110.

~~~sh
p=model.candidate_laws.unison_spindle.contact_echo
python -B -m "$p.crossed" temp/control temp/relays --generate "$LDC" --workers 4 --check
python -B -m "$p.blind" temp/field temp/control --generate "$LDC" --workers 4 --out temp/field.json
python -B -m "$p.blind_check" temp/field temp/control temp/field.json
python -B -m "$p.quiet" temp/field temp/control
lean model/candidate_laws/unison_spindle/contact_echo/Crossed.lean
~~~
