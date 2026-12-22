# A round trip with only one deadline clock

20 December 2026, before acquisition. The [released path](RELEASE.md)
needs a bound on the phase difference between two stations. Avoid
that assumption. Time a message and reply between opposite homes
on home 1's own clock. Keep Relay unchanged.

## 1 · Prepare four complete L0 histories

Begin with one vacancy at 1 and a double at 9. Hold both through
the first write. Use a ballot descending on the interior of each
of the disjoint paths below. Give the first contact on each path
priority by a closing error at the preceding write. Condition the
offers at the wires so an arriving vacancy continues, and so a
double at 9 stays there. Use a full turn on the first write as
in the angular calibration. No intervention after write 3.

* Write 2. Vary only the offer order on 1–0. When enabled the
  expected path is 1 → 0 → 4 → 7 → 17 → 12.
* Write 3. Independently vary only the offer order on 12–11.
  When enabled and triggered the expected path is
  12 → 11 → 10 → 15 → 5 → 1.

Run all four combinations through actual settlement, opposite legal
order and delivery to all twenty receivers. Keep any departure
from the planned movements. No postselection or forced detector sign.

## 2a · Two local decoders

At 12 read the local closing load after write 2. Predict zero
exactly when 1 sent. At 1 after sending, read the local closing
load after write 3. Predict zero exactly when 12 answered.
Without the first send there should be no dependence of the closing
load at 1 on the second switch. Require that the reply choice
leave the entire record through write 2 unchanged. For each switch
inspect the other opening offers at the time it is used. Track
the moving hand by the shared words as a separate check.

## 2b · A causal budget

Use the reference interval π/(6 ln 3) per active origin write.
If the signal starts after 1's first close, reaches 12, and its
answer is visible by 1's third close, two periods at 1 must
suffice. No clock at another station needs synchronization.
The patches have antipodal centres. In the measured chart every
cross product of corners is at most −1/√5. Use the resulting
minimum angle for both legs. Compare with the paired radar bins
from [the angular calibration](PATCH.md), allowing common
latency, arbitrary positive lapse and nonnegative turnaround.
This needs a common optical speed and localization for both
experiments. A scheduled signal may use a different channel.
State the alternatives and keep the response distinct from a
free particle and a measurement of proper time.
