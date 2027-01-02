# A sharp choice between a clock error and a registration delay

**2a and 2b · OW-27 calibration · Level-indexed repair v0.1, bounded Level 202, opening 1486.** Change the grant at 8 by one receipt. In two trials 38 sends the same two payments to 21 with **identical local records through both issues**. Observer 21 counts four receipt gaps from one payment to the next in the first trial and three in the second. With prompt propagation the mean proper gap over the four must be **three quarters** of the mean over the three. With steady receipt clocks, one registration must instead wait at least a full period.

Both extremes are attainable on all eight books of the original 1,004 trials. [Adding the wider square](EXPANDED.md) changes the answer. We can quantify the tradeoff exactly. The records fix the counts and the identity of the signals. The use of a local calendar and the propagation law below are hypotheses. Neither the response time nor the proper period is an archived duration.

## Change just the admission at 8

Use [the two-reading panel](../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/TWO_READINGS.md). Fix the priority, shift s, route, instruction and grant at 23. Take its threshold 118 and compare thresholds 113 (trial A) and 114 (trial B) at 8, adding $6s$ to both sites' thresholds. The [comparison](one_period.py) checks all 32 such pairs. The first payment on a directed link counts as one.

On **reversed priority** take payments $19+s$ and $20+s$ from 38 to 21. At 21 the former is receipt $55+3s$ in both trials. The next is $59+3s$ in A and $58+3s$ in B. The earlier registration has the same local history in both trials. The later issues at 38 are at entry $117+6s$ in both. Here an equal prefix includes the local signed entries through the event, the grant log to that point and even the incoming 19 and 40 clock marks reconstructed by [the delivery rule](PACKETS.md). These inputs at 38 do not distinguish the two trials through that issue.

Use the following conventions.

* Each station uses one function of its recorded prefix to assign a local date. Every successive entry is strictly later. At reception it assigns a nonnegative hold from first arrival to registration, also a function of that prefix. An independent input such as reading a first-light timer that distinguishes equal prefixes changes this test.
* On a fixed directed link first-arrival time is an increasing affine function of issue time in the two local units. This includes stationary laboratories with constant rates. Allow different origins, rates and flight times between trials. Two earlier common payments on that link have identical local prefixes at both ends. Their first-arrival dates are fixed by subtracting the corresponding holds from the registration dates. Thus two distinct date pairs fix the same affine map in both trials. A common nonlinear map on the relevant dates would suffice as well.

Write $I_A,I_B$ for the local intervals between the two registrations at 21 and $w_A,w_B$ for the holds at the second. The same first-arrival dates and identical earlier hold give
$$
 I_A-I_B=w_A-w_B.
$$
In particular prompt registration implies $4\bar Q_A=3\bar Q_B$. A single steady period Q requires $w_A-w_B=Q$. The sign predicts **which** trial waits longer. No reading of 38's clock in 21's units was used.

For a quantitative test let 21's dates differ from a fixed line of slope Q in its own units by at most e. Use one origin convention for the paired local records. The first registration date agrees exactly. If every hold is at most W then
$$
 \boxed{W+2e\ge Q.}
$$
One can instead bound the change in the second hold directly. If changing the earlier hold is allowed despite the equal records, the same calculation with a common flight map gives the weaker $2W+2e\ge Q$. Ties of local events or a changed first-light map require a separate check.

## A second comparison on the same trials

On **either priority**, name X the $(20+s)$th receipt at 8 from 3, and Y the $(39+2s)$th issue from 8 to 19. At 8 subtract Y's signed entry number from X's.

| Priority | A | B |
|---|---:|---:|
| Ordinary | 1 | −3 |
| Reversed | 2 | −1 |

The issuing prefix at 3 through X is identical in A and B, including all frames. The first two transfers on each link give the same early calibration check as above. If registration is prompt, X has the same date in both trials. At 8, Y is strictly earlier than X in A and strictly later in B. Thus **19 must register Y later in B** although it is receipt $39+2s$ in both. With slope c from 8 to 19 the difference equals c times the sum of the two positive gaps measured at 8. In particular a perfectly steady 19 with fixed local origin cannot repair prompt timing by adjusting only 21. See also the [one-frame distinction at 38](ONE_FRAME.md).

## Both bounds can be reached

To exhibit the whole frontier choose a common unit. Use target dates $12i$ at receipt i of 19 and $8j-6$ at receipt j of 21, so $Q=8$. Bound the absolute deviation of **both** clocks by e. Allow unrestricted handling subject to strict local order and the given grant positions. Use one static placement, as in [the strict control](PRIORITY.md), with each working link of light time $1/5000$. We check 992 original settings and the 12 separate [grant controls](../../../experiments/tidal_shape/registration/sky/RECEIPTS.md#changing-one-grant). Each horizon ends with its last recorded entries. The contacts to 42 are local issues with no registration here.

| Construction | Information available to each local rule | Distinct prefixes | Maximum error e | Maximum hold W |
|---|---|---:|---:|---:|
| Steady | Site and signed entries alone | 302,763 | 0 | 8 |
| Prompt | Also local priority, preparation at 3 and 10, local grants and incoming frames | 573,434 | 4 | 0 |

The second construction allows 3 and 10 to distinguish their own initial preparation by [the paid route](../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/switch.py). It uses no setting index or knowledge of a future grant. Interpolate the two calendars entry by entry, viewing the first as a function of the richer record. All constraints are linear in dates, holds and error bounds, with a fixed flight time. This attains every point on $W+2e=8$ between the endpoints. The earlier lower bound proves optimality. The [individual prompt schedules](PRIORITY.md) have no common-prefix constraint, which explains why they allow steady dates.

**How to verify the construction.** In units of $1/5000$ make a vertex for each distinct prefix at each station. Require at least one unit of increase along a local book. Match each internal issue u to its registration v by directed occurrence. Require $1\le t_v-t_u\le 1+5000W$. When two matches have the same receiving prefix, identify their issue dates by two opposite inequalities. This makes the hold a function of the receiving prefix. Add the bounds at 19 and 21. The [integer replay](one_period.py) propagates the lower bounds and then checks the final dates directly against **every** comparison. The two tables are existence witnesses. They assign times to the entries presented to them. Predicting the next payer or constructing an on-line physical detector from these tables is a further question.

Run **python3 -IBS one_period.py**. The two-reader marks are reconstructed, with both archived sponsor reports checked. Changing the permitted information, allowing a detector with another independent indication or allowing the flight map to change after the early payments could change the frontier. A source of stress, the spatial placement and the interpretation of the dates as proper time remain open on this law.
