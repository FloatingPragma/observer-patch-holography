# What do 37 deliveries force the clocks to do?

**2a and 2b · bounded Level 202, q97, seed 1477.** Observer 27 sends to 12 after the [source preparation and release from 7](../../experiments/tidal_shape/loops/SOURCE.md). They record 37 matched payments under the same purchase on each of three preparations. Can their clocks make a fixed delay and a constant relative rate work on this link?

**Only if the ticks vary enough.** Let each observer's spread be the longest duration between consecutive receipts divided by the shortest, in its own calibrated time over the tested credit range. The product of the two spreads must be **strictly greater than 5/2** for A and C, and **strictly greater than 6/5** for B. These thresholds are sharp for the isolated directed link. The observers need no common time origin, reference frequency or fixed phase of issue within a tick.

## The record

At the cut 18 has receipt count 57. Prepare A, B and C with the following original grants at 5, 12, 25, 35 and 27. Continue each on a copy with seven units at each of 0, 5, 12, 14, 25, 27, 29, 31, 44, 46, 50 and 71. This is the twelve-buyer survey in the [archive](../../experiments/tidal_shape/loops/source.json.gz).

| Preparation | Original grants | Opening receipts at 27, 12 | 27's outgoing ordinals to 12 after the cut | Credits already received at 27 | Corresponding receipts at 12 |
|---|---|---|---|---|---|
| A | 3,3,0,0,0 | 104, 152 | 26, 27, 28 | 173, 176, 179 | 224, 225, 230 |
| B | 4,1,1,0,0 | 104, 153 | 32, 34, 35, 37 | 191, 198, 201, 206 | 242, 247, 250, 256 |
| C | 4,0,1,0,1 | 103, 152 | 26, 27, 28 | 172, 175, 178 | 224, 225, 230 |

Match by ordinal along this one directed door. The [replay](gaps.py) reproduces all books with the [archive reader](../../experiments/tidal_shape/loops/source.py), then reads just the local words. Each issue with $x$ receipts behind it is strictly between receipts $x$ and $x+1$ at 27. The first lower bound is 27's last receipt at the opening cut. The remaining bounding receipts occur in the survey. The next two tests concern this same payment stream. The [six-observer test](ALTERNATING.md) uses the initial occupied turns instead.

## One purchase at a time

Test $R_i=\alpha+\beta S_i$, $\beta>0$, between the calibrated launch date $S_i$ at 27 and arrival date $R_i$ at 12. This includes constant travel time with a constant relative clock rate. It also admits arbitrary offsets. Assume strictly increasing dates, including at issues between receipts. Absorb the affine map into the sending dates. Write $X_n,Y_n$ for the two sets of receipt dates after conversion. We need
$$
 X_{x_i}<Y_{y_i}<X_{x_i+1}
$$
for each recorded pair $(x_i,y_i)$. Let tick lengths on the two books lie in $[l_X,h_X]$ and $[l_Y,h_Y]$ respectively. Apply these bounds over the spans from the first bounding receipt through the last one on each book. For any two payments with differences $\Delta x,\Delta y$,
$$
 (\Delta x-1)l_X<\Delta y\,h_Y,\qquad
 \Delta y\,l_Y<(\Delta x+1)h_X .
$$

On A, payments 26 to 27 require $h_Y>2l_X$. Payments 27 to 28 require $4h_X>5l_Y$. The product gives the claimed threshold. Even the best common upper bound on both spreads must exceed $\sqrt{5/2}$. With *uniform* receipt ticks at both observers, the late arrival gap per launch gap would have to exceed the preceding ratio by a factor **greater than 5/2**. C repeats the same comparison one sender credit earlier. On B the first two listed payments give $5h_Y>6l_X$ and the last two give $h_X>l_Y$.

**Why the bounds are sharp for all 37.** Temporarily allow equality at the ends of launch windows. The following interval bounds admit dates for every payment, including those outside the table.

| Preparation | First feasible pair of tick intervals $X,Y$ | Second feasible pair |
|---|---|---|
| A, C | $[5,5],[4,10]$ | $[2,5],[4,4]$ |
| B | $[5,5],[5,6]$ | $[5,6],[6,6]$ |

The finite check uses one variable for each local receipt date. Every upper bound $z_j-z_i\le c$ gives a directed edge $i\to j$ of weight $c$, and every lower bound the reverse edge with the negated weight. Add the two weak inequalities for each payment. Start all dates at zero, repeatedly lower any offending $z_j$ to $z_i+c$, and verify every inequality and both interval extrema directly in integers. Only the resulting certificates are used.

Interpolate the dates of the two solutions. On A or C the interval bounds become $[a,5],[4,2a]$ for any $2\le a\le5$. On B they become $[5,a],[a,6]$ for $5\le a\le6$. This covers every division of the critical product between the two clocks. To make all launches strictly interior, mix in a sufficiently small amount of any strict solution. One exists with uniform X ticks by placing the corresponding Y dates at the midpoints of the increasing X windows and interpolating. With uniform Y ticks, instead assign $X$ at the half-integer launch indices $x_i+1/2$ to equal the corresponding uniform Y dates, then interpolate and extend increasingly. This also handles an endpoint where one clock must remain uniform. Thus for any two allowed spreads at least one and with product above the threshold, choose the division below those caps and make the perturbation. Other local entries can be inserted in order. This certifies one direction only. Other links could impose stronger conditions.

## Four intervals suffice for a direct calibration test

Use A. Let $X(i,j)$ be 27's calibrated interval between receipts $i,j$, and $Y(i,j)$ the corresponding notation at 12. From the strict launch windows alone, an affine map on payments 26–28 requires

$$
 C=\frac{Y(225,230)\, X(174,176)}{Y(224,225)\, X(176,180)}<1 .
$$

Indeed the first launch gap exceeds $X(174,176)$ and the second is smaller than $X(176,180)$. The arrival gap ratio would have to equal the launch gap ratio. Each observer can use an arbitrary constant unit. No comparison of their absolute rates is required. On C decrease the sender indices by one.

A way to measure these four inputs is the [free-probe echo construction](../../experiments/tidal_shape/ECHO.md#the-clock-from-a-moving-fourth-tip) separately at each reader. Assume the required freely moving fourth tip, nondegenerate relative motion, range and phase histories and echo registration at these sites. Its [latency control](../../experiments/tidal_shape/ECHO.md#the-waiting-time-control) gives an inferred rate equal to the true one times $h^2$ up to a constant factor, for residual positive echo gain $h$. Thus the inferred duration integrates $h^{-2}$ against true duration up to a common local constant. If the largest to smallest gain ratios over the windows are bounded by $H_X,H_Y$, then

$$
 C\ \ge\ \widehat C/(H_X H_Y)^2 .
$$

Each interval ratio incurs at most the ratio of the extreme weights, even for fast variation within a window. Use a lower confidence or certified error bound on $\widehat C$ after other uncertainties. If the quotient reaches one, the affine account fails. As a control, uniform inferred receipt ticks give $\widehat C=5/2$. Even $H_X=H_Y=5/4$ then gives $C\ge128/125>1$. In contrast, an unrestricted gain can enlarge one estimated interval arbitrarily relative to the other. The tick counts and purchase are recorded. Neither the four echo intervals nor the gain bounds have been established on these preparations.

## A comparison that drops the bound on individual ticks

Keep preparation A and compare the twelve-buyer run with a separate purchase of seven units only at the six stations 5, 12, 27, 46, 31 and 14. The two clock rates may both change. Read three payments on each copy.

| Purchase | Directed ordinals | Already received at 27 | Arrival credits at 12 |
|---|---|---|---|
| Twelve buyers | 3, 6, 16 | 110, 119, 146 | 161, 169, 197 |
| Six buyers | 4, 7, 17 | 111, 118, 147 | 161, 169, 196 |

For any increasing triple of dates use the first interval divided by the second. Ask only that this ratio at 27's receipts **111, 119, 147** and, independently, the ratio at 12's receipts **161, 169, 196** transfer across the purchases. No ratio is assumed equal between observers. On C subtract one from each sender credit, including the anchors. The same proof applies.

On the larger purchase, 27 launches before the first anchor, after the middle and before the last. Its issue ratio is strictly **above** its anchor ratio. On the smaller purchase the inequalities reverse. At 12, however, the larger purchase ends at 197 instead of 196. Its arrival ratio is strictly **below** the smaller purchase's. Separate positive affine maps on the two purchases cannot reverse that ordering.

Quantitatively let $K$ be the early arrival gap per launch gap divided by the late arrival gap per launch gap, each trial using its own dates. The two anchor transfers imply
$$
 \frac{K_{\rm six}}{K_{\rm twelve}}>
 \frac{Y_{\rm twelve}(197)-Y_{\rm twelve}(169)}
      {Y_{\rm twelve}(196)-Y_{\rm twelve}(169)}>1 .
$$
The right side is $28/27$ for uniform receiver ticks on that span. Even exact transfer is stronger than necessary. Denote the two anchor ratios by $s_j,r_j$ at sender and receiver for purchase $j$. Multiply the right-hand fraction by $(s_{\rm twelve}/s_{\rm six})(r_{\rm six}/r_{\rm twelve})$ for the general strict bound. A lower limit of one on that product including the fraction is enough to reject two affine maps. This gives a direct calibration target with errors.

## What remains open

Changes in propagation, handling delay, clock spacing or a combination can all affect the comparison. The records alone do not measure continuously calibrated dates, free motion or curvature. Nor does the difference of the two thresholds imply that B has smoother physical clocks. For example, with unconstrained clock shapes one can make even uniform travel times consistent with the recorded event order, as [checked on all nine purchases](ALTERNATING.md#an-order-control). Calibrate the two triples independently, or resolve the relevant tick spreads with a phase reference on the same trial. Counting service visits would supply the missing clock by assumption.

Run `python3 -IBS gaps.py` in this directory. The inequalities use exact counts and the timing premises stated here. These are retrospective choices of informative payments, with C a routed control.
