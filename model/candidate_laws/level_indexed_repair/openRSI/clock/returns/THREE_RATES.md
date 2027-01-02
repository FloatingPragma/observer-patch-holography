# Three steady pairs with no joint steady clock assignment

**2b · Bounded Level 202, opening 1486.** Take A = 19, B = 21 and C = 3. On 124 measured preparations, each pair can date **all** its receipts at constant positive periods, with freely chosen origins, in the strict order established by the shared payments. The three cannot do so together. This tests exact steadiness in one common comparison chart. It leaves arbitrarily small variations possible.

Start with the [three-probe archive](../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/three_probes.json.gz), zero-based row 50, key `[false,0,1,0,2,"010"]`. The row and triple were found by searching. The [checker](three_rates.py) verifies the same links, pair calendars and weak joint calendar on zero-based three-probe rows 48–71 and two-reading rows 18–26. These are precisely the settings with first four fields `[false,0,1,0]` on the [four panels and twelve grant controls](PRIORITY.md). Controls are outside the 992 count. Failure of one of these fixed witnesses elsewhere leaves other witnesses open. **Translate the test with the preparation.** For shift s in the second field add $2s$ at A, $3s$ at B and C, and $6s$ at 8 to all receipt indices below. Of 992 settings, 48, 8, 32 and 36 respectively contain the five translated paths. None of the 12 grant controls does. All 124 admit the three separate strict fits and the weak joint fit. The reader checks the translated intermediate receipts directly by ancestry. The two directed link ordinals in the table are for the initial example.

Count receipts from one. Keep the entire signed order at each of the eight workers and match every issue to another worker to its receipt by directed contact and occurrence. Project this transitive order onto the clocks under test. No service order between unrelated events enters. An observer can have a regular proper clock and a varying rate in a comparison chart.

## Checking the three pairs

The books contain 102 receipts at A and 153 each at B and C. For each row below, assign dates $p i$ and $q j+o$ to the first and second observer respectively. For the translated comparisons change o on AC to $19+2s$ and on BC to $169-6s$. The AB and weak joint choices stay fixed. The units are arbitrary within each row.

| Pair | p | q | o |
|---|---:|---:|---:|
| AB | 6 | 4 | −3 |
| AC | 250 | 166 | 19 |
| BC | 236 | 238 | 169 |

At each receipt the checker merges the preceding local history with that of the paying worker at issue. It tracks each worker's latest ancestral receipt. These dates strictly separate every comparable pair. A finite partial order allows these dates to be extended to all undated events, placing intermediate events in the open intervals allowed by their ancestors and descendants.

## Five measured paths

Each row is a strict path from the first receipt to the last through 8. The middle entries give the occurrence numbers on the two directed links and 8's receipt counts at registration and at the onward issue.

| Path | First link | At 8 | Second link | Weight |
|---|---:|---:|---:|---:|
| A18 → C27 | 38 | 56 → 56 | 19 | 4 |
| C30 → A20 | 10 | 60 → 61 | 20 | 6 |
| C30 → B31 | 10 | 60 → 61 | 21 | 1 |
| B35 → C34 | 12 | 68 → 68 | 23 | 3 |
| A24 → B37 | 48 | 72 → 72 | 25 | 2 |

Add each last date minus its first, weighted as shown. The sum is positive. On each individual book the coefficients of both origin and period cancel. Hence no three steady clocks give these comparisons.

Five is minimal **for cross-clock order comparisons among three steady clocks with all pairs passing the full projected order**. With at most four comparisons some clock is incident to at most two. Fit the other pair first, preserving any transitive constraints through that clock. Insert the one or two required dates for that clock in their allowed order and interpolate a positive affine calendar through them. This meets those four comparisons. The same argument requires at least three distinct readings per clock in an obstruction. The table uses exactly nine.

## What rate variation follows?

For the non-strict inequalities the dates $3i, 2j-2, 2k$ work on **all three complete receipt lists**. Perturb by a positive multiple of any strictly increasing numbering of the finite causal order. As the multiple tends to zero, each longest to shortest interval ratio tends to one. Thus the infimum of the largest ratio is exactly one. This does not exhibit a spread bounded away from one by order alone. In particular it differs from a worst-case claim for a totally ordered word.

An independent positive lower bound $d$ on each directed flight in the same chart would change that conclusion. With nonnegative waits each row costs at least $2d$. The second and third rows also contain the entire interval $E$ between receipts 60 and 61 at 8. If $m_X,M_X$ bound the individual intervals on clock X from below and above, expanding the weighted sum gives

$$
32d+7E\le 8(M_A-m_A)+4(M_B-m_B)+12(M_C-m_C).
$$

This even excludes joint steadiness at zero flight duration if 8 measures positive spacing between the two receipts. The numerical lower bounds on flight and spacing remain additional measured premises. The equality of receipt counts at 8 in three rows makes no assertion of zero waiting time.

## One interval on a moving relay

Measure E as the **proper duration on 8 from receipt 60 to 61**. Use the shifted numbers throughout when s is nonzero. The two paths from C30 share this interval. This gives a stronger test with no lower bound on individual flights and no assumption on the motion or forces at 8.

Support A, B and C at fixed locations in the [conformal plane](RADAR.md#why-a-finite-echo-carries-the-past-pulse). Use common units and $1\le F\le H$ on the relevant segments, including the endpoint phase intervals. Let $D$ be the initial spatial distance from A to B. Use the actual proper intervals of the three laboratories. Define
$$
\begin{aligned}
W={}&4(A_{20}-A_{18})-2(A_{24}-A_{20})\\
 &+2(B_{37}-B_{35})-(B_{35}-B_{31})\\
 &+3(C_{34}-C_{30})-4(C_{30}-C_{27}).
\end{aligned}
$$
No synchronization enters this sum. In common phase $S=\int du/F$, W is exactly the sum of the five endpoint gaps with the table weights. For $\Delta_X$ the longest minus shortest receipt interval in the indicated stretch at X, the comparison is
$$
 \boxed{6D+7E\ \le\ H W\ \le\ H(8\Delta_A+4\Delta_B+12\Delta_C).}
$$

For the first inequality multiply each phase gap by H. It bounds the corresponding increase in u from above. The signed longitudinal displacements cancel in the weighted sum, leaving at least the weighted chart travel times. Write $x,y$ for the initial distances from C to A and B. The paths A to C, B to C and A to B cost at least $4x+3y+2D\ge5D+x$. For the two remaining paths choose the **same event**, receipt 61 at 8. Getting there from C30 costs at least E in chart time because the elapsed proper time between 60 and 61 is at most the chart time when $F\ge1$. Count this shared segment with total weight seven. From that single event to A and B the remaining times, weighted six and one respectively, sum to at least D by the triangle inequality. This proves the lower bound and even allows adding x. Expanding W into individual receipt gaps gives the upper bound.

**A direct check.** If 19 and 21 have regular receipts and F is one, 3's average period from 30 to 34 must exceed or equal its average from 27 to 30 plus $D/2+7E/12$. If 8 stays fixed, replace $6D$ in the lower bound by $12a+6b+14c$ for its initial distances a, b, c to A, B, C. Each path then covers its two spokes in addition to any counted time at 8. The [frequency comparison](SWEEP.md) can constrain a and b on supported links when the source turns on later. Use H for the windows of the five paths. Retain errors on the intervals, on their unit conversions, on H and on the ranges. Agreement in order alone gives no value for them.

Run **python3 -IBS three_rates.py** for the full projections, controls, paths and weights.
