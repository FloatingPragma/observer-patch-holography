# Which other observer can recover the missing interval at 29?

**1 January 2027 · 2a and 2b · [PC-001069](https://openrsi.foundation/openrsi-physics/commons/p/PC-001069/) · bounded Level 202.** Observer 16 receives a reply from 29. In two preparations the entire journal of 16 with 29 registered agrees through settlement. Yet 29 received either zero or one other payment between hearing 16 and replying. On a fresh copy, 16 can recover that count with **75 as the registered clock, six receipts later**. Of all the clocks the standard instrument allows 16 to register, only 75 can distinguish these two preparations in the measured window.

This tests a finite requirement for changing clocks. The comparison must retain enough information to identify both ends of the interval. It supplies no quantization of the gravitational constraints or conversion to proper time.

## Which readings belong together

Use the [U57 experiment](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/repeated/intervals/turns/relay/occupied/insert/traffic/prefix/loop_work/README.md) on seed 1477, q97. Retain both short sources, Late and Early ($e=0,1$), the grants to 52 after U51 and 54 after U52, and both service orders. Uj is the closing receipt from 33 in group j at 16. Grant 14 and 48 one unit each, either after U57 or after U58. Let $x,y$ indicate that the respective grants were made at U57. Each subsequent choice of registered peer uses a separate copy with the same grants.

Match the 86th payment from door 0 of 16 with its receipt at 29. Match the 92nd payment from door 1 of 29 with its return to 16. The latter is **reply 92** below. The original registered books give the send and return at 16 on credits $256+e$ and $258+e$. The report of 29 at 16 is 239 on the receipt just before the return. At 29 a payment from 14 precedes the one from 16 exactly when $x=1$. A payment from 48 follows it before the reply exactly when $y=1$.

| At U57 | 29 hears 16 | 29 issues reply 92 | Receipts between at 29 | Report of 75 on 93 | On 94 | On 95 |
|---|---:|---:|---:|---:|---:|---:|
| Neither | 240 | 240 | 0 | 144 | 146 | 149 |
| 14 only | 241 | 241 | 0 | 144 | 146 | 149 |
| 48 only | 240 | 241 | 1 | 144 | 144 | 149 |
| Both | 241 | 242 | 1 | 144 | 144 | 149 |

Replies 93, 94 and 95 reach 16 at credits $261+e,264+e,267+e$. The instrument records the latest foreign credit delivered so far. With 75 registered, let $D$ be the increase of that number from reply 93 to 94. Then

$$
y=1-D/2.
$$

The local detector needs just the two readings on matched replies. It learns no funding label directly. The controls 93 and 95 alone miss the difference. Moving the grant at 14 changes the immediate report of 29 by one and leaves $D$ unchanged. On the mixed pair the **only** differences in the sequence of reports of 75 at 16 through clearance are at credits $264+e$ through $266+e$.

## Why 75 is the first available clock

The [registered update](../../service.c) takes the maximum of the received and previously known credit for each registered observer. Induction over the local histories and matched payments gives its value at each receipt. It is the latest credit of that observer in the causal past of the receipt, including the receipt itself. The maximum is unchanged by any reordering respecting these predecessors.

The [reader](contact.py) works backwards. Whenever a local entry is required, include the preceding local prefix and the issues matched to all its receipts. Iterate to closure. This is necessary for every causal past, and sufficient because there are no further order generators. The set of contributing stations is identical across the four arms at each given tick. Every contributing station has at least one receipt in the included suffix, so its own new credit dominates any earlier mark. For a station with no such receipt only previously known marks at contributing stations can enter. Those opening records are shared across the arms for each fixed source, launch and choice of peer.

Here are **all** stations whose latest causal receipt count differs across the four arms. The last column further requires a difference between the middle rows and eligibility as a peer of 16.

| Credit at 16, subtracting $e$ | Varying causal counts | Eligible and distinguishes the middle rows |
|---|---|---|
| 257 | none | none |
| 258–260 | 14, 29, 48 | none |
| 261–263 | 29 | none |
| 264 | 14, 48, 54, 75 | 75 |
| 265 | 14, 48, 75 | 75 |
| 266 | 48, 75 | 75 |
| 267 | none | none |

The [engine](../../engine.py) requires the peer of the even anchor to be odd. The causal counts of 14 and 48 at reply 92 are $277+2x$ and $182+y$. These are deductions from compared books. They are unavailable as passive reports to 16 in that registration. With 29 registered the report is $240+x+y$. All earlier entries up to U57 precede the grant choices. From U57 to credit $257+e$ only three issues and that receipt occur at 16.

At reply 94 the route $75\to48\to29\to16$ carries the credit $146-2y$. Working backwards along each contact and taking its last available receipt recovers that value. The route $75\to54\to33\to16$ gives 141 in every arm. The full causal calculation proves that no competing route carries a newer mark. The operations written by 75 itself agree across the grants. The information comes from which of its credits has reached 16. This is a retrospective test on the U57 records. It uses a different preparation from the [earlier U52 bids](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/repeated/intervals/turns/relay/occupied/insert/traffic/prefix/loop_work/local/PLAN.md).

## An exact obstruction and its repair on copies

Write $B$ for the report of 29 on reply 92 minus 240. Keeping only the 16 and 29 registration loses the distinction between $B=1$ from $x=1$ and $B=1$ from $y=1$, even if the reader waits until clearance. No randomized decoder of that record can have worst-case error below one half on the missing bit. A fair guess on the tied outcome attains this bound and the other two outcomes are unambiguous. Conversely, the full 16 sequence of reports of 75 depends only on $y$ at fixed source and launch, so it cannot identify $x$.

On matched copies retain the pair $(B,D)$ with allowed values from the table. The inverse is $y=1-D/2$ and $x=B-y$. The original receipt and issue at 29 are $240+B-y$ and $240+B$. Consequently a switch from the two dates to $(B,D)$ and back preserves every event probability for every mixture of these four preparations. With independent draws of the grants this inverse need not work. For instance, $B=0$ and $D=0$ together would give $x=-1$. The result requires repeatable commands or records that certify the match across copies.

The [seven proposed calendars](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/repeated/intervals/turns/relay/occupied/insert/traffic/prefix/issue_pair/reverse/INTERVAL.md) still permit the same receipt-to-reply duration $5-\tau$ in both mixed arms. They have the same payment orders and hence the same reports just calculated in each arm. A recovered count cannot choose physical flight times or prove unitary changes of quantum clocks.

## What if the laboratory can repeat only the distribution?

Individual matching is unnecessary for **probabilities** if both registrations sample the same unknown mixture of the four grant choices. Let $b_0,b_2$ be the probabilities of $B=0,2$ at 16 with 29 registered, and $p$ the probability of $D=0$ with 75 registered. The two endpoint distributions are compatible exactly when

$$ b_2\le p\le 1-b_0 . $$

Indeed the unique joint distribution of the two grants has weights

$$
 (P_{00},P_{01},P_{10},P_{11})=(b_0,\ p-b_2,\ 1-b_0-p,\ b_2).
$$

The two extreme $B$ outcomes identify their respective preparations. Counting all $y=1$ fixes the remaining split. Nonnegativity is sufficient by applying the measured table to these weights. Thus the two registrations recover the probabilities of **every** pair of endpoint dates at 29. In particular the first date is 241 with probability $1-b_0-p+b_2$. This is a testable prediction for a separate record at 29. Its absolute error is at most the sum of the three marginal errors. A violation of either inequality larger than the corresponding two errors excludes a common mixture on this calibration.

The test can miss some drift. For example equally mixing the two single grants in the first run and equally mixing neither with both in the second gives $B=1$ always and $p=1/2$. The marginals fit the first mixture despite the change. Repeat the joint comparison at 29 on both batches to expose it. These are exact design comparisons. Sampling uncertainty would have to be supplied in an experiment with random grants.

## Replay

Run `python3 -IBS contact.py` for the exact retrospective comparison using [the payment records](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/repeated/intervals/turns/relay/occupied/insert/traffic/prefix/loop_work/earlier.json.gz) and [the roster and opening](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/repeated/intervals/turns/relay/occupied/insert/traffic/books.json.gz). The 16 histories include repeated prefixes and 608,464 matched payments. The two short source choices duplicate the payment records. There are eight distinct settings.

Run `python3 -IB contact.py --native` with NumPy and the reference law's native build prerequisites. This also reruns the [U57 preparation](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/repeated/intervals/turns/relay/occupied/insert/traffic/prefix/loop_work/priority.py) with the [whole-home registration](../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/repeated/intervals/turns/relay/occupied/insert/acquire.py) for 16 and each of 29 and 75, in both sender orders. All 64 copies reproduce the ordinary suffix operations. The native check compares the reports to the calculated values and tests the two full histories at 16 with 29 registered for exact agreement on the mixed pair.
