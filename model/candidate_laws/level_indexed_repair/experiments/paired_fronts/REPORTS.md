# How many separations do two signals resolve?

Observers on level-indexed repair v0.1 distinguish a third separation
when two sources share a beacon date. Two ordinary signals on a surface
also explain every reading. The final law remains open.

## 2a · Calibrate with two beacons, withhold the third

Use the [opening plan](PLAN.md) and [full settlements](acquire.py).
Each even receiver groups its receipts in threes. Its first two
beacon dates relative to the centre give x and y. The third gives
−x−y. For a displacement (x,y) the predicted first group is

    d(x,y) = max(|x|, |y|, |x+y|).

There are 19 measured positions within two groups of the centre.
Launch two marks with equal first coordinate, or one for coincident
launches. The two beacons date the launches. The [reader](read.py)
uses only these dates and the earlier calibration to predict what
the third beacon and 19 receivers will record.

Each of four openings gives all 75 ordered launch positions, 131
third-beacon dates, 2,489 station dates and 5,625 joint completions
correctly. They use 382 on complete Level 2, 2302 on complete Level
3 with either intake priority and 1338 on bounded Level 202. On
Level 3 with stock two, even supplying the original chart gives
only 14, 5, 1,117 and 2,323 correct respectively. Only seven of
19 positions keep their original two beacon readings relative to O.

For the four opposite launches at each full opening the centre
itself writes the pair page on the later receipt. None of the
other 21 surveyed books keeps that original. This is a local
comparison. It gives no evidence that the same page spread.

## 2b · Compare complete reports

Write two matched positions as (x,y) and (x,z). The predicted
delay until both reports arrive is the larger of the two delays.
For differences (a,b,c) in the three coordinates this is the norm

    D(a,b,c) = max(|a|, |b|, |a+b|, |c|, |a+c|).

The [contact reconstruction](paths.py) follows each payment from
issue to receipt by ordinal. It checks the observed masks, then
starts from each of four later group closes. All 22,500 comparisons
per full opening reproduce the opening delays. On the light opening
10,683 agree and 11,817 differ.

A unit ball contains seven repeated positions and 17 ordered pairs
sharing x, including the centre in each count. All distinct reports
are at distance at least one. In dimension n the disjoint open
balls of radius 1/2 around such points fit inside radius 3/2.
Scaling volume gives at most 3^n points for any norm. Thus this
metric needs three dimensions even on this menu. It has flat faces.
For example (0,1,0) and (0,1,1) are different midpoints between
(0,0,0) and (0,2,0). Round spatial cones remain a separate premise.

For a regular patch continuing this rule with no shortcuts, at fixed
x there are 2r+1−|x| choices for each remaining coordinate. Hence

    B(r) = sum from x = −r to r of (2r+1−|x|)^2
         = (14r^3 + 21r^2 + 13r + 3)/3.

The interval between central reports n groups apart contains
the sum of B(min(j,n−j)) over j from 0 to n. Counts including tips
are 2, 19, 36 and 111 on the measured spans 1 through 4. The
leading term on the regular extension is 7n^4/48. The shared
coordinate is a restriction on how we combine two reports.
Counting one arm alone gives cubic growth. Letting both vary
freely gives fifth-power growth. These are counts of constructed
reports. They give no independent measurement of physical volume.

## What if source order is hidden?

Each [blind detector](BLIND.md) gives just the group when it has
all required marks. The detector knows which marks it needs.
The [inverse](blind.py) gets five numbers. Four give the extremes
of x and y. Only the two possible ways to pair those extremes
remain. The minimum of x+y distinguishes them unless a coordinate
coincides, in which case both assignments give the same unordered
pair. The sixth number checks the maximum of x+y.

On Level 3 and bounded Level 202 separately the inverse recovers
all 190 unordered pairs. It predicts 190 sixth readings and 3,610
interior dates. Searching the possible adaptive choices shows that
five of these six detectors are necessary in the worst case.
With equal x guaranteed, three suffice and are necessary. All
47 such pairs and their 893 interior dates agree. Without that
guarantee the first three readings have only 68 distinct outcomes
for the 190 alternatives. On stock two, only two answers are
accepted and both have the wrong location.

### Which separations survive a change of direction?

Compare the largest change among the six readings with the least
maximum travel needed to match both endpoints. Two assignments
are available. Sorting along each coordinate separately minimizes
the largest change there. If either pair has equal values on an
axis, either assignment works on that axis.

Suppose each pair shares at least one of x, y or x+y internally.
For different shared axes only one axis needs sorting. For the
same shared axis the other two orders are linked, in the same
sense for both pairs, so one assignment again works. This proves
equality of the two distances in this class. The [check](separation.py)
confirms all 5,253 comparisons of the 103 eligible pairs on each
full panel. This extension was found after reading the records.

On all 190 pairs the six readings underestimate travel in 1,710
comparisons. In 399 they indicate one step when two are needed.
The six-reading unit ball contains 12 pairs with equal x, and
28 without that restriction. The latter exceeds the bound of
27 for a normed three-dimensional space. Dropping the restriction
changes the metric problem.

## 1 and 2a · When the missing work itself moves

On the [alternating opening](MOTION_PLAN.md) each station normally
pays through three doors. With q units missing, the unused contacts
are the q doors immediately before its ready door in reverse order.
Its next ready door moves back by q. Thus a shared site with an
unfinished turn can change the next missing contact even when the
two shortages visit at different times.

The [reader](motion.py) uses the first outgoing contact of each
station and the opening shortages. Neighbours reconstruct the
later missed payments from their own receipts. Each of the 35
nonblank preparations agrees through six handoffs per panel.
Of 28 double withdrawals, 14 on Level 3 and 15 on bounded Level
202 depart from adding the two single runs. In nine and ten cases
respectively the first encounter is simultaneous. With the extra
reserve all 35 disturbances on each panel stop after one handoff.

Twelve pairs on each panel start with equal x. None keeps that
condition in the panel through all three later even stops. By
the end, 13 of all 28 pairs on Level 3 and 20 on bounded Level
202 are inside the panel. Leaving the panel is loss of coverage.
Allowing a new shared axis at each stop admits three and four
complete histories respectively. Only one and zero keep a fixed
axis. There is no established conserved third coordinate, particle
identity or rest energy. The [clock comparison](README.md) tests
the dates on these preparations.
