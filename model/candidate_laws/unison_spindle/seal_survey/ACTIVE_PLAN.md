# Can two receivers test all three coordinates from shared signs?

**2a and 2b · Follow-up to the private seal comparison.** Use
the same 176 Spindle histories, the eight matched Loom controls
and no private signs. Work on writes 2 through 24 or the active
stop. Count each measured sign once per panel.

* At the first selected central group of each write try the first
  child tip with the same entrance test as on the final group.
  Look for the next read of the hand starting there after this
  write. Follow any exchanges to the actual receiver. Keep the
  forecast of an always reset hand and a hand carried locally
  even on a reset as controls.
* For calibration take hands with a complete preceding quiet
  write with all three entering pairs equal. Trace the path of
  the hand until a shared read. Keep at most one setting triple
  per read. At every contact follow both paths to identify
  any other forecast that depends on those settings. Thin the
  comparison to avoid all such overlaps using only the schedule
  and transaction words, preferring fewer affected readings.
* Use the half-normal erasure controls on each setting and
  on all three, as in [the design](POWER_PLAN.md). Compare
  predictions by an independent path calculation and verify
  all measured signs used are present at both receivers.
  Use a separate family at 1% with 200 sets and 16 comparisons
  per set. This is a follow-up on archived data.

The goal is to test the same setting and response mechanism
on shared measurements. The entropy derivative of the entire
transaction register on the last cut cannot be transferred to
earlier contexts without including their later responses.
