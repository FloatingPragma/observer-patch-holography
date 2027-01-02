# Which signal must leave later?

**2a and 2b · OW-27 calibration · Level 202, opening 1486.** Observer 23 reverses the order of two payments from 38 and 40. A clock reading only the signed history and local grants at each site cannot explain this reversal with prompt registration in a static laboratory or in the same supported plane. With the two carried counts allowed as well, just **one count on one incoming payment at 38** can distinguish the two issuing histories. In the plane, 38 must then send later by at least the **sum** of the two observed gaps at 23.

## Two trials and two signals

Use [three probes](../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/three_probes.py), ordinary priority, zero-based rows 0 and 8. The settings are $(0,0,0,0,n,000)$ with spacing n equal to 2 or 3. Use entry numbers starting at one and count each directed link separately. Match the following two signals.

| Signal | Issue entry in both trials | Registration entry at 23, n=2 | Registration entry at 23, n=3 |
|---|---:|---:|---:|
| X, 38 to 23, payment 23 | 133 | 261 | 262 |
| Y, 40 to 23, payment 85 | 299 | 262 | 259 |

At both senders the entire local tape through issue and all local grants to that point agree. This includes side order and the inputs needed for balances and hands in the fixed preparation. At 23 the histories have already separated. After entry 257 the smaller setting grants one unit there and the larger one does not. Registration could depend on this difference.

Use also the [incoming frame reconstruction](PACKETS.md). The two carried counts through Y at 40 agree throughout. Through X at 38 the **only** incoming difference is on entry 132, receipt 66, from 21. The counts of 19 and 40 are $(42,42)$ versus $(43,42)$. The first count also survives the maximum update through issue. Thus one bit, equality of the counts on that frame, separates the two histories at the last receipt before X. This is reconstructed from the signed transfers by the [delivery rule](../../../service.c#L34-L58). The compressed tape does not separately archive those transient frames.

**Second route.** In the same trials the 23rd payment from 10 to 23 also reverses against Y. It leaves 10 at entry 134 and reaches 23 at 260 versus 261. Even the entire signed book and local grants at 10 agree. Two incoming frames there differ before issue, at 132 and 133. The comparison at 38 isolates a single difference.

## What the reversal excludes

Require strict order within each book. Each station's clock assigns a date from its local prefix through the event by the same rule across trials. Include all locally posted grants. We compare this rule with one also allowed to read every incoming pair of counts. Either rule may remember its entire input and depend on site. The clock has no setting label, undisclosed elapsed durations or access to the other stations' histories. Allow separate positive affine conversions of the clock readings to physical dates in each trial.

**Static test.** On each directed link let registration be an increasing affine function of issue in the two readers' units. The function can be different in the two trials. This includes static direct propagation with fixed local clock rates, even with a separate constant delay per link in each trial. On both links the first two payments have identical prefixes at each end across trials, including all incoming counts. Their two distinct date pairs fix the affine function, so it must be the same in both trials. Equal issue dates for X and Y would now force equal registration dates across trials for each, contradicting the strict reversal. The argument needs no distances or synchronization.

**Common plane test.** Allow nonlinear propagation. Use the [supported plane](MARGIN.md) with the same aligned profile and directed flight increments in both trials. Use the first two receipts at 19 as two common phase dates, as holds for the same central k and period there. No value of the exposure or range enters. The [first-light map](SWEEP.md) on a supported link with increment d is
$$
 T(s)=U^{-1}(U(s)+d),\qquad U'=e^q.
$$
Require direct issue and registration at first light. Again the two early payments on each link of
$$
 19\longrightarrow8\longrightarrow21\longrightarrow38\longrightarrow23\longrightarrow40
$$
have identical prefixes through the respective endpoints, even with the carried counts. Two distinct common physical dates and equal local readings force the same affine conversion at 19. Therefore its first two issues to 8 have the same phase dates across trials. The common transfer map gives two identical arrival dates at 8 and fixes its conversion too. Continue down the chain. This locks the conversions at 38, 23 and 40 without assuming their origins. Consequently identical issue readings for X and Y again contradict the reversal.

With all incoming counts retained, Y still has the same phase date. Let $g_0>0$ be the interval at 23 from X to Y on the smaller setting and $g_1>0$ the interval from Y to X on the larger one. Denote the two issue dates of X by $s_0,s_1$. For nondecreasing F, $0<T'(s)=e^{q(s)-q(T(s))}\le1$. In common proper units,
$$
 s_1-s_0\ \ge\ T(s_1)-T(s_0)=g_0+g_1>0 .
$$
This is a prediction for the issue clock at 38. A common clock using just the stated inputs would have to respond to the changed count or its retained consequences. The distinction alone does not prove that such a clock fits the rest of the books.

**What a hold can hide.** Keep the calibrated early comparisons and both issue dates fixed. If $w_X^i,w_Y^i$ are delays from first light to registration in trial i at 23, the same reversal instead requires
$$
 (w_X^1-w_X^0)+(w_Y^0-w_Y^1)=g_0+g_1 .
$$
At least one delay changes by at least half that sum. The [common calendar with holds](MARGIN.md) shows why the sign alone cannot prove a change of emission. Variable geometry or field history across trials, a different local input or ties settled by priority can also invalidate the prompt comparison. No durations or optical identifications were measured by this replay.

## All ordinary spacing comparisons

Fix priority ordinary, shift s, route, supply and the three choice bits. Compare any smaller and larger spacing among 2, 3 and 4. Write $h=s+n_{\rm smaller}-2$ and $z=42+2h$. Use X at directed ordinal $23+h$ and Y at $85+4h$. They leave at local entries $133+6h$ and $299+14h$. The only differing frame at either sender through issue arrives one entry before X, from 21 at receipt $66+3h$ of 38. Its two readings are $(z,z)$ and $(z+1,z)$. X registers first at the smaller spacing, Y first at the larger. Run **python3 -IBS one_frame.py** for the [replay](one_frame.py) on all 192 comparisons from 192 ordinary settings. Each setting participates in two pairs.
