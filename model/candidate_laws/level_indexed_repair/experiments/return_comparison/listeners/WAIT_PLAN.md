# Count the missing turns

The inside loop order comparison suggests a more specific clock.
In a trace restricted to the old twelve books at 2302, the longer
tour from a forward triple passed an odd station which had the
date but paid a different contact first. The next group could
send the report. That wait cost two receipts on forward and one
on backward. Each cost one issue group. Test the group counter
using the same saved books and the two ongoing acquisitions.
This is a follow-up analysis, not a fresh simulation.

## 2a · Calibrate one contact, predict another

Read a local turn whenever a station starts a new group of issues
after receiving. Count the initial group, if any, as group zero.
Match sender, door and ordinal to the original receipt. Date its
acceptance by the next group at the receiving station. When
several credits arrive before that group, keep their order and
use a common group date. Call the difference of the receiver and
sender indices the shift of this ticket.

Use only the first ticket each way on five successive ring edges
0 to 1 through 4 to 5 and the six outward edges. Require a shift
sum of one in both directions together. Choose offsets making
each transit half a turn in this convention. Predict the two
directions of the unused 5 to 0 contact and all subsequent tickets
on all twelve edges through sender groups 4 to 16 inclusive.
Also count where the first failure occurs. Check each arm,
including the four individual adjustments. Require all directed
contacts to be sampled. Compare the three outside listeners'
independent pairs of receipts to their turns.

## 2b · Subtract only waits recorded by the sender

From each of the 18 starts in the [inside forecast](CIRCUIT_PLAN.md)
read the two tours and both orders. At a requested relay date find
the next actual ticket to the named neighbour. Charge the intervening
groups locally. Check the recipient actually got this ticket at
its first confirmation, and whether the transmitted date skipped.
Test the prediction that a six-contact tour advances the original
clock three groups plus all such waits. Each double tour should
advance six groups plus its waits, whatever the order. The
first-receipt comparison can fail even if the group date agrees.
Keep both tests. On the outside triangle check whether the
earlier two-step and four-step reports can travel on the same
successive triples followed by one outward payment. All costs
are instrument readings on a prepared patch. A conversion from
these group marks to proper time remains to be demonstrated.
