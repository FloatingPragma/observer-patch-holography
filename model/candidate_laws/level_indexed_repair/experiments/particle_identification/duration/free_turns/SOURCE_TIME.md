# Five returns from an earlier calibration

**At observer 12 the interval from the first payment by 27 to the return from 5 has duration 5R in a specified family of clocks.** R is the effective round trip between 5 and 12 on single receipts and single issues. It includes local handling. The [comparison](SOURCE.md) gives early, joint and late returns under ordinary service after a supplied preparation. The calibration uses only an earlier part of that same history. This is a retrospective inference on bounded Level 202, level-indexed repair v0.1. The final law remains open.

## 2b · Timing hypotheses

Assign each intake one date, increasing between distinct intakes at one station. For each immediate payment from an intake at i to an intake at j, let the difference of those dates be a positive number

    d(i, j, number received together, number paid together, position in the outgoing burst).

Allow a separate value for each tuple. Assume the values transfer across the preparation and later releases. For the two initial issues at 27 treat a purchase of two as one intake of two. This last identification and the absence of other memory in the delays are hypotheses. No simulator date enters.

## 2a and 2b · Which comparisons fix the duration?

Use the [earlier purchase of 97 at 5](../../../source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/books.json.gz), before the weak trial, the single grant at 0, the funding at 5 and 12, and the relocation. The archive SHA-256 is `0a15835af179cf282939ae99803bec89581c3a5755d78ac4972697b90672dd9f`.

Group consecutive receipts on the 152 pages. Ignore each first group, since a vacancy can absorb the first arrival without a reply. After that, a worker retains one resident and every intake produces an immediate issue. The first three consecutive issues after it, or all if fewer, belong to the first service opportunity. Keep the ordinal of every payment before filtering. The [reader](source_time.py) joins the two ends of each retained ticket, giving 2,953 equations.

Choose a root in each connected component of the intake graph. Along a tree, add or subtract the delay symbol on each ticket to express every date relative to the root. Each remaining ticket gives a relation among the symbols. The reader reduces these rows over the rationals. A predicted difference holds if subtracting its claimed value leaves a row that reduces to zero. A consistent positive timing exists by the [immediate service construction](../../../collective_current/flight_clocks/contact_clocks/CLOCK.md). That construction supplies a witness, never a clock input.

The equations have rank 267 in the delay symbols. The following consequences all have zero residual.

- On the twelve links used by the source and the three reference routes, every single-issue round trip has the same value R. Individual directions can differ.
- The first and second issues from 27 to 12 and 44 in the opening pair each have the same delay as the corresponding single issue.
- In the early control, 10 receives from 3 and 25 in one intake. The two paths imply the same date there. The first outgoing issue to 3 has the single-issue delay even in this pair.

Subtract the first arrival from 27 at 12. The source makes five round trips. The three references traverse two, five and six reciprocal pairs respectively before their final passage from 27 to 12. The latter delay cancels. The differences between reference and source are therefore **−3R, 0 and +R**. Each agrees in sign with the observed ordering at 12. The zero means a common intake at the resolution of the books. No duration in seconds follows.

**A comparison outside the two routes matters.** Even assuming one delay per directed link, the twelve stations on the matched routes alone leave the delay from 96 to 71 free. Their 735 retained tickets give eleven independent relations. None contains that term after elimination. A small change of this delay shifts the arm difference and can preserve all strict local orders, by continuity on the finite graph. Adding the 26 tickets shared with observer 100 raises the rank to thirteen and forces the difference to vanish in that simpler model.

## What the comparison leaves open

Allow the preceding payer to affect the next delay at a station. The retained calibration has no single receipt from 12 at 5 followed by a single issue to 0, and no single receipt from 27 at 46 followed by a single issue to 27. Either term can then change without affecting any retained calibration equation. The actual joint return supplies information missing from that enlarged calibration. A recurrence of these same local conditions in an independent comparison would test transfer.

A [separate comparison](PAYER.md) uses additional purchases to cover the missing payers. It also removes the need to date a whole intake at once.

Even exact equality of total delays leaves travel and processing [indistinguishable](../../../collective_current/flight_clocks/contact_clocks/widths/wire/FLIGHT.md). No independent proper clock, species assignment or rest mass follows from a job price and this comparison.
