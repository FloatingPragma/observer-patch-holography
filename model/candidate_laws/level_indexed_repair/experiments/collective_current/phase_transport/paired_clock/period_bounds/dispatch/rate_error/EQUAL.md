# Could every payment take the same time?

**2a and 2b · Yes on the six [two-frequency releases](TWO_RETURNS.md).**
Give every matched delivery through settlement the same duration d.
Keep the six phases for P and H, the contact period T and the dates
(k−3)T+s for the 144 leaf receipts reported at H. Even then **every
0 < d/T < 1/2 works**. Immediate recording on all links changes
which clocks fit. It also makes a prediction about two local gaps
that observers could test independently.

## Five payments force a longer second gap

On the first free placement take P = 662994, H = 662999, U = 663003,
V = 662996, D = 663006 and F = 663005. Follow five matched transfers,
counting operations from one. A left arrow goes against the direction
in which we read this line.

    H51 → V32 < V33 ← U34 < U35 → D50 < D51 ← F47 < F48 → P56

Write G for the sum of the four positive local intervals marked by
less-than signs. Cancellation gives P56 minus H51 equal to d+G.
H51 is issue code 1 and P56 is receipt code 5. With the phases
0,u,v,r,s,t and the first placement's H offset u+d−s, their
difference is also t−T−u−(u+d−s). The two direct round trips give
2d = 2s−u−T = t+s−v−T. Hence

    (v−u) − u = G > 0.

The second issue gap exceeds the first. This rules out all three
[smaller grids](../../../../../../particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/CLOCK.md)
under exact equal delivery. With waiting allowed elsewhere they
still fit. For example, the 1/18 grid has second gap minus first
equal to −T/9. The extra delays on U34 and F47 must together exceed
T/9 even before pricing G, since the other three extra delays have
the opposite sign. At least one exceeds a direct flight.

## Smallest common grid for P and H

Write the consecutive phase gaps as a,b,c,k,b,f, including the
wrap. The repeated b follows from t−s = v−u. The direct comparison
gives 2d = c+k−f. The path P3 → S1 < S2 → P4 gives c > 2d.
Thus b > a and k < f < c+k. In positive integer slots this needs
a and k at least one, b, c and f at least two. Ten suffice with
gaps **1,2,2,1,2,2**. This assigns d/T = 1/20. The grid controls
only P and H. Other observers may subdivide further.

The [checker](equal_flights.py) assigns a variable to each issue
and dates the matching receipt exactly d later. Each local step
then gives a lower bound between two issue dates. In these books
the resulting directed graphs are acyclic. Propagate bounds in
order and verify the dates, including every one of the **115,971**
matched deliveries. This also works at the two weak limits in
[the original table](TWO_RETURNS.md), where local dates can tie.
Divide by T and interpolate the ten-slot solution with either limit.
This preserves every delivery equality, all report dates and strict
local order at every interior point. The two limits are excluded
by positive travel and positive turnaround.

## A report has its own delay

On the six [forty-grant releases](crossed/README.md), the same
ten-slot clock fits P and H through 104 contacts with all **119,838**
matched deliveries taking exactly d when the leaf dates are free.
A constant delay for reports from Y would now fail.

Here are the operations for two releases at each placement. H first
learns of the indicated Y receipt on the last listed payment. The
table uses operation indices even for receipts.

| P | Release | F pays P | F pays Y | P reports to H |
|---|---|---|---|---|
| 662994 | Early | 12 → 15 | 13 → 5 | 23 → 19 |
| 662994 | Late | 161 → 185 | 159 → 53 | 192 → 186 |
| 1728332 | Early | 18 → 19 | 20 → 7 | 29 → 25 |
| 1728332 | Late | 167 → 188 | 166 → 55 | 198 → 192 |

At each placement the P interval from receipt to report starts
and ends at the same phases and spans the same number of turns
across the two releases. On the second placement even an arbitrary
fixed price per completed P code suffices. The two P words have
identical code counts.

Suppose each of the three directions F to P, F to Y and P to H
has its own stable delivery duration. Subtract the two delays from
Y's indicated receipt to H's first report. The P spans and all
three delivery durations cancel. F pays P first on early and Y
first on late. Consequently

    report delay on late − report delay on early
      = F's gap between payments on early + F's gap on late > 0.

This implication needs neither equal distances between different
readers nor synchronized origins. It tests the assumption that the
elapsed span at H can stand in for elapsed time at a leaf without
a correction for reporting. With variable delivery delays the
[three earlier grids](crossed/README.md#two-clocks-at-the-same-energy)
can instead preserve the reporting delay.

Run `python3 -IBS equal_flights.py` for these assignments and the
specific payments. The underlying replay commands are in
[the original](TWO_RETURNS.md) and [the follow-up](crossed/README.md).

A [comparison at F](leaf_prices/README.md) tests two additional
duration assumptions on the original releases. They would fix the
answer time at Y from an interval on the slow branch.
