# Can one endpoint respond to the other's recorded request?

20 December 2026. Before acquisition. Test the [timing problem](../watch/ROUND.md)
on unchanged [Relay](../law.py) with only endpoint actuators. Separate
existence from typicality. The tests use complete L0 settlements.

## 1 · The apparatus

One vacancy at 1 and one double at 9, every other home single.
Take 64 independent noise streams numbered 0 through 63 with master
202612209. Use each once with its ordinary uniformly random ballot
and once with the previous fixed ballot from the two paths. Try
all four settings A and B per stream and ballot. These are paired
interventions, not 512 independent starts. Keep every outcome,
including stops, false answers and failures to reach the far side.

Draw all opening errors as usual, except that 1 and 12 each set
only their own error to −12 on each of their contacts during writes
1 to 3. Units are input standard deviations. Leave the other end
of every comparison alone. No other home receives any instruction.
Keep all closing errors, port dynamics, detector draws and priorities
ordinary. Allow no intervention after 3.

* On write 2, A=1 sets 1's own input on 1–0 to +12.
* On write 3, B=1 sets 12's own input on 12–11 to +12 **if and
  only if the committed last local word at 12 on write 2 showed a
  vacancy**. Take that reading online immediately after commitment.
  Otherwise use the ordinary hold at 12. There is no readout of a
  simulator field, unsent message or other origin in the decision.

Audit a second legal order using the resulting local policy choice
and the uninstrumented law. Check all twenty deliveries, including
the local inputs to the decision. No directed path through the middle
is prescribed by the offers, even with the fixed ballot.

## 2a · Can either observer decode its input?

Define R as a vacancy at the last contact of 12 on 2 and Y as a
vacancy at the last contact of 1 on 3. Count an earlier halt as zero.
Each decoder has just its own last contact and availability at the
deadline. Report R under each launch. For A=1 compare Y under the two
B settings on all trials. Count false positives, misses, stops, actual
opportunities and the paired difference. Never infer a reply from Y
without a comparison. Y can be positive without any request arriving.
With A=0 flipping B should have no effect. Require a positive paired
difference for evidence of a particular successful round trip, and
verify any such case by the contact path. Report uncertainty on the
probability of a paired difference at fixed apparatus separately.
Test the structural positive-probability argument even on a null.
A terminal sign, a late seal and time to settle must never help decode.

## 2b · Compare clocks

Use each origin's own reference π/(6 ln 3) per active write. Check
whether receipt as a local word can precede import of the distant
version. Separate the two-clock forward test from any two-period
round trip measured at 1. Use the [previous radar assumptions](../watch/ROUND.md)
only conditionally. Existence of a faster causal comparison constrains
a universal propagation bound. Its frequency and its availability
to observers with no actuators require their own tests.
