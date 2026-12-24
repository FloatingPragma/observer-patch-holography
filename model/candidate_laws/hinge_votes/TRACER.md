# Can one observer measure the range and distinguish opposite changes?

[Hinge Votes](README.md) · [Plan and follow-ups](TRACER_PLAN.md) · [Releases](tracer_trial.py) · [Readings](tracer.json) · [Audit](tracer_audit.py) · [Tests](test_tracer.py)

**Home 192 measured a distance of sixteen contacts to a changed region using the spread of three numbers.** Its two other lanes placed that arrival at position sixteen on its own calibrated sequence. With either of two launch changes, the first reading also identified which change occurred. Home 192 needed no known path or sign history for this measurement.

The result holds for the first signal on a unique shortest path in a prepared regular patch. It measures distance to a region of emitting homes in contacts. The [surface rule](RAYS.md) accounts for it. Changing the launch changes the transmission at a fixed arrival position. Separating processing from travel, measuring proper length or time and identifying a physical energy remain open. Hinge Votes is a candidate. The final law remains open.

## 1 · What is carried

At each lane of three words $x$, take the square of the mean projection $M$ and the remaining square $F$.

$$
M(x)=(x_0+x_1+x_2)^2/3,\qquad
F(x)=\sum_{i<j}(x_i-x_j)^2/3 .
$$

At a given home the [reflection](README.md) uses exactly the same orthogonal matrix on all three corners. It commutes with the mean projection even when its coefficients depend on all the words. Each routed lane permutes the corners with a common sign. Hence the two sums of squares are separately conserved. A region can gain either one only by the excess of incoming over outgoing values on its boundary. The two quantities can still affect one another through the reflection coefficient.

Prepare a uniform launch with ordinary magnitude $b=2$ or $3$ in every corner. The difference square vanishes everywhere. Switching all signs at one home before repair leaves it zero. Now change the opening vote at one sixfold corner and a distant partner while keeping the settled signs. At each of the six incident homes one launch entry in every lane changes from $b$ to $5-b$. The change in the sum of both squares is $+150$ for $b=2$ and $-150$ for $b=3$ per region. In both cases each of the 30 lanes adds $2/3$ to $F$. Thus an initially empty channel carries **20 units per region** in both preparations. There is no negative difference square.

These are two changes relative to different backgrounds. The controller supplies that choice of alternatives. The launch square sets the subsequent local normalization in this law. The experiment does not release a freely moving particle.

## 2a · Weighing the signal from outside

Every first receiver just outside the six homes receives one exceptional word in one lane. Its other incoming words are ordinary in magnitude. The incoming spread (largest minus smallest) is one. That gives the same reading in either preparation. The local square divided by the launch square at this first receiver is

$$
s_1=1+\frac{\pm5}{15b^2}.
$$

With zero earlier contrast, the reflection passes the difference into either onward contact multiplied in magnitude by $k(s)=2/(3+2s^2)$. The next receiver therefore distinguishes the two by the ratio of spreads. The detector gains must agree. For a surplus it reads $144/385$ and for a deficit $1458/3539$. All 120 such comparisons agree across the ten releases with altered votes. They share inputs.

In calibrated units sum $F$ over the six first incoming signal lanes. Multiply by five to recover the initial difference square. Alternatively sum over the twelve next lanes and multiply by $5/(2k^2)$ using the inferred coefficient. Both recover 20 with interval radii below $10^{-9}$. This inference uses the stated number and type of launches. The assignments of homes to rings and the matching of contacts are supplied here.

## 2a · The first signal farther away

Normalize by the ordinary launch magnitude. A receiver at distance $d\ge2$ knows this scale in its own detector units from its first group. Assume one fixed positive gain. Follow a unique shortest path from the closest incident home. All other incoming lanes and both retained lanes still equal the quiet solution when the first change arrives at each step. The [phase calculation](PHASES.md) applies to the uniform sector at the relevant positions. Each altered lane has two equal entries and one exceptional entry because the onward reflection adds the same quiet terms in every corner. Signed routing can change the position and sign of the exception.

Let $w_d$ be the spread in these units. The [range calculation](TRACER_BOUND.md) gives, with $W_d=w_d/(2/5)^{d-1}$,

| Launch change | Lower bound on $W_d$ | Upper bound |
| --- | ---: | ---: |
| Deficit | 0.32 | 0.37 |
| Surplus | 0.43 | 0.50 |

The intervals at neighbouring distances cannot overlap because $0.50(2/5)<0.32$. The [reader](tracer_inverse.py) intersects the measured spread interval with both bands at every possible distance. It accepts a unique pair only. A reading compatible with zero can allow all distances from some point on. The bound assumes a regular quiet domain covering the causal past, however large the chosen distance. It guarantees no particular sphere size or detector resolution.

## 2b · Timing, forecasting and locating the same event

1. Set the gain to $3/b$ before rounding so the two ordinary calibrations are identical. Each home keeps the first two groups and stops at the first detectable contrast. The controller hides that group's position. Supply only the two untouched lanes at that event to the [phase comparison](tracer.py) once the changed lane has been flagged. Check positions 3 through 16 against the quiet template fitted from the first two groups. Different homes use their own calibrations.
2. With the clock reading and the incoming sign from the first group, enumerate all possible sign sequences to this receiver. Use the [first-signal equation](TRACER_BOUND.md). Give the reader one of the repeated words on the disturbed lane. Withhold the exceptional value, its spread and the source. Keep every compatible sign sequence and launch change. Predict the exceptional value before opening it.
3. Separately compare bearings using the supplied cyclic contact table. Enumerate every corner whose nearest incident home is at the measured contact distance with a unique shortest approach. Check the last contact and transport the exceptional corner to the observed slot. Then include the incident signs read across the patch in the first group and keep only paths compatible with the repeated word. The first comparison does not require the sign table. Neither comparison uses the coordinates of the embedding sphere.

The [releases](tracer.json) give **244** remote readings. At 48 fractional bits every spread determined one distance and launch change. All matched the phase positions. The repeated word independently selected one sign sequence and change given that position. Each forecast of the exceptional entry fell inside its measured bin. With just the contact range, entry lane and exceptional slot, 94 readings left two possible corners. Adding the signs selected the prepared corner in every case. This localizes an initial change on a known contact network. It does not reconstruct a third spatial direction.

At the new distance sixteen, home 192 still had corners 14 and 645 before the signed comparison. The latter selected 14. At 16 fractional bits the range method still identified the distance and change through eleven contacts in the tested cases. At twelve it admitted both signs. At thirteen a surplus also admitted a deficit at twelve, and a deficit allowed a tail extending to arbitrary distance. At fourteen and beyond both releases allowed tails. This comparison scores the coarser detector at the same event selected by the fine detector.

### One reading that can be checked by hand

At home 192 in the last preparation, the alarm was in lane two, numbering from zero. The first magnitude in detector units was three. Here are the three words in multiples of $2^{-48}$.

| Change | First and third words | Middle word, withheld | Spread in bins |
| --- | ---: | ---: | ---: |
| Surplus | −924501703246132 | −924501276472264 | 426773868 |
| Deficit | −924501458111284 | −924501766743285 | 308632001 |

Divide the spread in bins by $3\cdot2^{48}$. Only the bands at distance sixteen contain these values. Multiplying by $(5/2)^{15}$ gives 0.470692 and 0.340393 respectively. The two quiet lanes also select sixteen. With that clock reading, the repeated word leads to predictions of −3.284488330991537284 and −3.284490072784098429 detector units for the middle word. Each rounds to the listed integer after multiplying by $2^{48}$. With 16 fractional bits all three words in both releases instead read −215252 in multiples of $2^{-16}$.

## 2a and 2b · What changed besides the first arrival?

Predict the outgoing spread from the preceding home. At its first change the local ratio is one plus the excess square on that one incoming lane divided by $15b^2$. The [local calculation](tracer.py) uses the measured words and the quiet template from that home's signs. Multiply the measured incoming spread by $k(s)$. Every forecast agreed to the stated errors. Replacing $k(s)$ by the fixed quiet coefficient $2/5$ missed 238 of 244 comparisons. The six remaining ties are the two releases at distances 14 through 16. The arrival positions did not separate the two loads at any of the 122 paired comparisons.

This tests a change in response with the same count of contacts. It does not fix a travel interval in physical units. For instance, [different local processing intervals](CONTACT.md) with compensating travel intervals reproduce the same contact counts and returns. There is no independent timing of the reply inside a group.

Count the remaining fraction of the original 20 by adding inward and subtracting outward $F$ at each boundary. Here are the fractions in the six homes alone and in the region extended by two contacts, rounded to three decimals. The partner lies too far away to contribute in any window.

| Pilot | Level | Centre | Corners | Turn | Groups | Six homes, surplus / deficit | Extended, surplus / deficit |
| --- | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 14130424 | 2 | 15 | 104, 160 | 0 | 6 | 0.621 / 0.657 | 0.930 / 0.906 |
| 14130425 | 3 | 63 | 586, 639 | 0 | 12 | 0.118 / 0.492 | 0.899 / 0.816 |
| 14130426 | 4 | 192 | 12, 41 | 0 | 16 | 0.328 / 0.476 | 0.883 / 0.751 |
| 14130427 | 3 | 63 | 586, 639 | 1 | 12 | 0.639 / 0.440 | 0.899 / 0.748 |
| 14130428 | 4 | 192 | 14, 38 | 2 | 16 | 0.330 / 0.330 | 0.716 / 0.664 |

Four fifths remain in the six homes after one group. The first increase is at group three in eight releases and at group five in both rotated Level 3 releases. The signal returns as well as spreads. The two Level 3 preparations even reverse which load keeps more at twelve groups. The comparison supplies no stable mass ordering or persistent species.

## When several paths meet

The distance theorem assumes a unique approach. An observer may have no independent assurance of that condition. Keep every other receiver meeting the same depth and chart bounds. This adds 98 comparisons with several paths at the smallest distance. Test the first detectable contrast through the end of the quiet domain, using the largest lane spread. The [single-receiver test](tracer_multi.py) sees no path count or source label.

| What the receiver can infer | Comparisons |
| --- | ---: |
| Correct sign and distance from the bands alone | 82 |
| Unique but wrong answer | 10 |
| No matching band | 4 |
| No detected contrast in the window | 2 |

A stricter test accepts all 244 earlier readings and rejects all 98 here. Two reports are silent, 58 change several lanes, four give no range and fourteen fail to match the range to a unique clock reading. The last twenty fail the predicted exceptional word test. This finite separation leaves other geometries and preparations untested.

**Two earlier witnesses recover the missing responses.** Supply the addresses in the timing panel, including both classes of path, and the cyclic contacts and first signs on the disk. Use only the first three received groups at the panel homes. Choose the first two homes by address with contrast at the third group. Each must independently identify the corner and the change by the repeated-word test. Homes 5 and 10 agree on corner 586 on both Level 3 preparations. Homes 28 and 30 agree on corner 12 on Level 4. Both load changes work in each case.

The [joint reader](tracer_merge.py) forecasts all later first approaches in the panel before opening their subsequent records. At the first possible change, let $v_i$ be the change of incoming column $i$, and $x_i$ its quiet value per entry. Start with the one exceptional launch change on each incident home. Follow all contacts going one step farther from this inferred region. The [one-path calculation](TRACER_BOUND.md) extends by replacing its $\delta$ and onward change with

$
\delta=\frac1{15}\sum_i(2x_i\mathbf1^T v_i+\|v_i\|^2),\qquad
v'=k(1+\delta)\left[\sum_i v_i+\delta(D-\delta z)\mathbf1\right].
$

Indeed each arriving column contributes separately to the change in square. Only their sum enters the weighted reflection at an onward contact. On that contact the incoming change is still zero, so the direct subtraction adds no change. Induction on contact distance determines each earliest report from the two witnesses and the supplied chart. The calculation uses no later or retained simulator words.

All **882 withheld entries** in the 98 comparisons fell in their predicted bins. Keeping only the first predecessor at each encounter, in local slot order, missed 348 entries and at least one per report. The sum changed at the predicted position in every case. The still-quiet lanes independently identified that position. At homes 109 and 205 on Level 4 the sum changed at five but the first detectable contrast came at seven in both releases. At Level 3 home 15 on the original disk, the sum changed at five while the observation window ended without detectable contrast. Differences can cancel to detector precision even when the sum responds.

The same trial supplies the chart, address panel and preparation family. These are held-out predictions of later records in a joint reconstruction. Whether the witnesses could communicate the prediction to a particular receiver before it hears the signal is a separate question.

In the report each `other` row gives home, depth, first contrast position or a missing value, number of changed lanes, signed range options and the stopping reason. The `joined` block supplies the witnesses, inferred source and change, then each receiver, first change from quiet, compatible positions, whether the sum changed, and word misses using all predecessors and using just one.

## Resolution and replay

Use the [reserved settings](TRACER_PLAN.md), root zero and the complete sphere. The first four pilots also give uniform and sign-switch controls at both backgrounds. Both controls have zero contrast throughout. The final pilot tests only the two altered openings. The timing panel requires a unique shortest path, distance at least three, and distance plus contacts to the centre at most the chart radius. This leaves no timed home on Level 2. The count of eligible receivers per sign on the remaining four pilots is 24, 60, 24 and 14.

The [audit](tracer_audit.py) uses 144 fractional bits and the [execution bound](../hinge_ratio/PATCH.md) with an independent rounded replay. Check the first three Level 2 groups against an unrounded run including both channel totals. The observer detector requires one bin throughout each execution interval. It uses exact first integers and recovers quiet second readings on the grid of fifths. The 48-bit word error is bounded by $\epsilon=2^{-49}$. The error of a spread is at most $2\epsilon$. The ratio and prediction checks propagate balls with 128 bits of working precision. A missing match, multiple source signs or any change to the counted results fails the replay tests.

For the boundary account all recorded words have magnitude at most 100. In three times $F$ a lane contributes three squared differences. Its error is at most $6\epsilon(400+2\epsilon)$. In sixteen groups at most 96 such terms enter a single home balance, counting one term per lane. Summing over at most 24 homes and dividing by 60 bounds the fraction error below $10^{-8}$ before reporting to millionths. The [checks](test_tracer.py) also compare every home account with the retained and external columns in the independent replay. Only this audit uses the internal columns.

In the [report](tracer.json), each remaining row gives fractions in millionths at radii zero through two. Each timed triple gives the receiver, clock position and whether the fixed coefficient missed. Each blind row lists the receivers sharing that result, counts of fitted paths, correct hidden entries, compatible signs and signs using the spread at known position, the signed comparison's corners, distance with the launch sign, coarser alternatives, the start of any unresolved tail and the corners before using signs. Negative distance entries encode deficits. The SHA-256 digests follow the [law convention](README.md#replay).

~~~sh
python -m model.candidate_laws.hinge_votes.tracer_trial
python -m pytest -q model/candidate_laws/hinge_votes/test_tracer.py
~~~
