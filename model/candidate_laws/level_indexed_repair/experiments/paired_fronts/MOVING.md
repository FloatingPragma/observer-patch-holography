# Which count gives the same time on a moving path?

**Two stations at opposite ends of a line agree on the two spans
bracketing each target.** A reference interval and one with a moving
endpoint each cover two elementary rectangles on their common line.
Including transverse reports changes the comparison. The first
interval contains 269 reports and the second 146. Under regular
refinement even the sign of that difference changes. The limiting
fourth roots still disagree by about 2%.

These are measurements and calculations on level-indexed repair
v0.1. We can predict one station's reading from the other. The
identification with physical proper time and the final law remain
open. [Original count plan](MOVING_PLAN.md) · [Follow-up on a line](AXIS_PLAN.md)

[Three flashes and six receivers](TRIANGLE.md) bound how much reporting
delay a static flat interpretation of the first arrivals needs.

## 1 · What is an event here?

Use the complete Level 3 sphere around O = 2302 and the bounded
Level 202 chart around O = 1338. Keep placement 1, use seed 1843,
four units per working station, three beacons and no further
admissions. Repeat Level 3 with receiving priority reversed and
separately with stock two. Each trial runs through settlement.
[Acquisition](moving_acquire.py) · [Recorded books on Level 3](moving-3.json.gz)
· [Reversed priority](moving-reverse.json.gz) · [Stock two](moving-thin.json.gz)
· [Bounded Level 202](moving-202.json.gz)

A local date t is the close of 3t receipts. Date zero is the
opening at that station. Match the first two beacons as in the
[earlier comparison](REPORTS.md), getting x and y. Withhold the
third, expected at 8−x−y. Launch independent labels in batches
of at most five to check all 61 by 61 directed delays. In the
beacon books, follow actual issue and receipt pairs by contact
and ordinal. Include the order of local entries. Check whether
a path links each pair of closes with dates from zero through
eight. The path prediction uses the earlier light measurements.

| Preparation | Distinct addresses | Third date | Directed delays | Path decisions |
| --- | ---: | ---: | ---: | ---: |
| Level 3 | 61 | 61 | 3,721 | 167,445 |
| Level 3 reversed | 61 | 61 | 3,721 | 167,445 |
| Bounded Level 202 | 61 | 61 | 3,721 | 167,445 |
| Level 3 stock two | 34 | 25 | 988 | Refused |

The first three rows reproduce every comparison. The stored books
are prefixes of full settlements. A path is a dependency the team
can reconstruct after comparing books. We do not assume that one
observer received the complete collection, or that each possible
message was actually attached to a payment.

## 2a · Two outside clocks

Where the second and third dates agree, x+2y = 0. Use the stations
at x = −4 and 4 as L and R. Cycling the beacon names gives three
choices of line.

| Panel | First pair | Second pair | Third pair |
| --- | --- | --- | --- |
| Level 3 in either priority | 1518, 2246 | 1902, 2214 | 2550, 2182 |
| Bounded Level 202 | 576, 2420 | 1830, 1136 | 1848, 908 |

At L find the last close with a path to the specified target entry
and the first close reachable back from it. Compare each reading to
the corresponding one for a reference at O. Count returns from any
one of L's three neighbours. Each contributes exactly one reply per
group after a matching issue on that door. The [reader](axis.py)
checks those replies against the other book. They need no identity
of the circulating unit. Repeat separately at R.

Call L's two differences w and s. Predict R's readings in the
opposite order. The target's address and date select the two
bookmarks. They do not enter the return counter. We use nine
targets for each reference, with s,w independently 0, 4 or 8.
They have x = (s−w)/2 and group (s+w)/2 after the reference
group in the mounted chart. Reference groups four and five
keep the brackets inside the recorded range from zero to 17.
All 162 pairs of differences agreed after reversal. These are
comparisons using shared paths, not independent samples.

## 2b · From the line to a pair of reports

For the [paired-patch construction](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
take two labelled reports with the same s. Keep the two transverse
readings u = x+2y and v from the respective arms. Keep the average
W of their w readings and forget the split. Equal weights, a common
launch, this matching rule and the choice of directions are supplied.
We have no observation of phase equivalence. The two arms use the
same panel. They do not establish independently fluctuating fields.

On the line both transverse readings vanish. For a comparison
between two classes ask whether some representatives have forward
paths on both arms. Check the order before assigning any duration.
It is exactly the product order in s and W. The plan called this
a grid of nine classes. That describes the rectangle through W = 4.
Averaging 0, 4 and 8 also gives 6 and 8 beyond that rectangle.
We retained and tested all fifteen classes.

An elementary rectangle is an interval of four classes whose two
middle members are incomparable. Count them in each interval without
using coordinate differences. On this grid the spacings are 4 and 2,
so eight times the count predicts the product of the two differences
inferred independently at R after averaging. This holds in all 1,620
ordered comparisons including equality, 540 with positive product.
The average discards information. A pair with w readings 0 and 8
and a pair with readings 4 and 4 have equal W. The stations can
still distinguish the two pairs in the original records.

For (s,W) = (4,4) and (8,2) the product is 16. The two rectangle
counts are equal. A flat Lorentz interpretation of that line
with the two measured null directions must assign equal squared
intervals. A homogeneous quadratic form vanishing on both axes
is proportional to sW. This implication needs no relative choice
of units for the two null directions.

## What changes off the line?

Use t relative to the local opening, s = t+x and w = t−x.
[Count the reports](moving.py) from O to a final class with both
transverse readings zero. Require a single intermediate representative
with actual paths both from the start and to the chosen end on both
arms. Pool duplicate reports only after testing those paths.

| Final s,W | Free split | Equal w throughout |
| --- | ---: | ---: |
| 4,4 | 269 | 111 |
| 8,2 | 146 | 0 |
| 8,0 | 19 | 19 |

All three panels passing calibration agree. Even at W = 0 there
are distinct transverse routes between the tips. On the regular
extension no omitted station can increase these particular counts.
Each end has w at most 2W. Its time plus its range from O equals
the larger of s and its w. Every intermediate range is at most
half that sum by the two path inequalities, hence at most four.
An arm ends by group eight. A shortcut outside the measured roster
would need to change one of the checked paths to affect this test.

[Exact refinement calculation](VOLUME.md) · [A different reading of the transverse routes](ROUTES.md)

Run `python3 -IBS moving.py`, `python3 -IBS axis.py` and
`python3 -IBS moving_limit.py` here. With NumPy and a C11 compiler,
`python3 -IB moving_acquire.py` repeats all 56 settlements and
their reversed traversals and checks the uncompressed records.
