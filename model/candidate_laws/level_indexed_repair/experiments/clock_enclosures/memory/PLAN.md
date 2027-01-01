# Does a clock calibrated on direct returns survive another route?

**2b · Level-indexed repair v0.1.** Start with the
[ordinary free releases](../../particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/free_release/README.md).
The final law remains open. This comparison tests a timing
hypothesis about the observers' books. The rule that settles
the books stays fixed.

## Calibration already explored

On bounded Level 202 take W, N, P, Z, 32670726 and 32676864.
Use the 243 ordinary openings with stocks 2, 18, 3, 3 in
N, W, P, Z order and the 81 reversed-funding controls with
stocks 18, 2, 3, 3 at exterior setting zero. These are all
calibration data. The earlier discovery of a failure on a
six-contact return at exterior setting one, opening 2021,
also used this archive.

A reader assigns a positive increment to each local entry.
The lookup depends on the reader and the last k signed door
codes through that entry. At the start use the available
prefix. Sum the increments after one receipt up to and
including the next. Only these receipt intervals are timed.
An issue's position in the book is known. Its date within
the interval is free. Do not query the opening, funding,
scheduler or a remote book for a clock increment.

Assume directed contacts are causal in the same geometry.
Test paths on which proper duration between two local receipts
is at least the sum of the durations on enclosed local spans.
A single incompatible sum rejects the assignment under that
hypothesis. Require a common conversion to time units across
readers, allowing a fixed factor per reader in the table.

## New transfer test

The frozen table in [prices.json](prices.json) uses six codes,
including the new entry. It has 1,407 positive increments.
The [capture](acquire.py) checks its SHA-256 before starting.
These numbers fit the books from the original 324 releases.
One unit is arbitrary. No other length or conversion has
been assigned to it.

Freeze the table before the new acquisition. Use the same
two collars and opposite traversal orders with stocks
18, 2, 3, 3. Change the common exterior hand from zero to
one and two. Run all 81 openings per hand to settlement
with ordinary service. Check the original empty books,
identical local charts on shared addresses and exact agreement
of the two captures. Keep the two settings separate.

Count previously unseen table inputs. Test the six readers
in all ordered pairs. A return consists of two receipts at
one reader enclosing two receipts at the other. Allow every
causal path through the recorded books. A single inner
duration greater than the outer one rejects the frozen table
on maximizing paths. Score a return only if
its two compared spans have all required increments. Report
the coverage separately. Keep every failure, including a
failure of just the stronger test that all proposed dates can
be made increasing on one line. An order on one line gives a
sufficient construction. Its failure alone need not refute
a clock in curved geometry.

For a failed frozen table also ask whether **any** strictly
positive table of that memory can pass on the combined
records. A refit answers the existence question only.
The readings have no calibrated conversion to seconds.
