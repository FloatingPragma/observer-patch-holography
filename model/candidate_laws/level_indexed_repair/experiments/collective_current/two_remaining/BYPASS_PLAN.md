# Read an appointment by going around the ring

The [six new openings](CADENCE_PLAN.md) gave 41 errors in 3,271
predictions. A second analysis of the same records left two ties
and located the other 3,269 deliveries, including all 41 misses.
Test that rule on seeds 83507 to 83512 without changing the sites,
preparation, sampling window or contacts.

## 2a · Local comparator

Repeat the intake and credit predictions. Keep the same scored
tickets after the twelve anchors, including all the misses.

## 2b · Pooled comparison

Remove **both** directions of one ring contact at a time. Retain
the number and order of each station's intake blocks and only the
immediate payment matches on the other five contacts. Give each
such payment one step of separation. Give successive local blocks
at least two steps of separation. For every dated issue on the
test contact find all receiver block numbers compatible with
one more step from that issue's intake. Supply the sending block
only. A single answer makes a call. Keep all ties and check every
one for inclusion of the recorded block.

We expect the given sets to include every observed delivery by
construction, including initial anchors. For the later tickets
test the stronger forecast that at least 99 percent give a single
answer. Report ties separately on the local clock's errors.
These are pooled predictions about the withheld matching. The
readers can use earlier and later reports from the other contacts.
The steps count payment comparisons. No assumption of equal
physical travel times enters this score.
