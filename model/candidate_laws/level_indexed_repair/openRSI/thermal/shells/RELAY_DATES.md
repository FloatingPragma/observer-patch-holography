# Three intervals inside one short relay

**2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** The proposed square-root rates and fixed local prices can fit every [endpoint mark](WHOLE_HOLD.md). They make a risky prediction for two other observers. **At 8 or 23 the longest interval between successive completed intakes must exceed 1.58 times the shortest at that same station.** For clocks that date individual receipts the bound is 1.10. Each observer can choose its own unit. No extra acknowledgement, comparison of clearance times or upper bound on waits is needed.

[Exact replay](relay_dates.py) · [Original records](seven.json.gz) · [Clock family](RATE_LIMITS.md) · [Optical and release tests](TWO_SIGHTS.md)

## Five readings of the same pair

Keep command, shift and route zero, thresholds 113 and 118. Count from first clearance. Test the two priorities separately. Use rows 1, 4, 6 and 7 of the [seven preparations](SEVEN_PLAN.md). Number purchases from one. On row 1 use the following path at each k from 1 through 103.

| Station | Signed posting within purchase k | Event |
|---|---|---|
| 19 | 393 | Receipt $198k-1$, then issue to 8 |
| 8 | 1083, 1086, 1088 | Complete three intakes, then issue to 21 |
| 21 and 38 | 555 and 483 respectively | Receive in turn and pass to the next station |
| 23 | 874, 876 | Complete two intakes, then issue to 38 |
| 23 | First posting of purchase k+1 | Issue to 40 |
| 40 | First posting of purchase k+1 | Receipt $150k+1$ |

The [direct matches](ONE_BOUNDARY.md#an-extra-delay-on-the-direct-return) use the ordinal of the payment on each directed contact. At 8 the opening intake of the three includes the $66k$th payment from 19. There is an intervening reply to 19 at posting 1087. We can keep the following intake as well because the issue from 8 to 21 comes at 1089.

At all five indicated completions at 8 and 23 the carried marks are $(198k-1,150k-2)$ relative to the initial 121 and 122. The preceding completions at 1079 and 872 have three fewer from 19. This is a reconstruction by [propagating the latest receipts](two_returns.py) on the signed paths. Both components at the selected events arrive from within that purchase and dominate any inherited marks. The signed words repeat 104 times. Receipt order inside the first intake at 8 changes with priority. Its completed reading survives. Identical marks alone leave the payer, the arrival itself and earlier records observable.

## How short is the relay?

Date each gap of 19 and 40 by its own fixed positive duration for the pair of ending phase and advance of the opposite mark, including at cuts. The stationary multiplier from 40 to 19 is normalized to one on row 1. On the other three rows use the same $z\ge51031/50000$, including $\sqrt{25/24}$. Keep independent origins. These are hypotheses about the effective durations. The clocks of 8 and 23 need only have constant positive conversions on row 1 and respect the path orders.

In units of 19 let $a_i,b_j$ be receipt dates of 19 and 40 on row 1. The period $P=a_{396}-a_{198}$ also separates successive starts of the following windows,

$$
 0<W_k=b_{150k+1}-a_{198k-1}<P/173 .
$$

The carried mark gives the lower bound. For the upper bound use the two lists FIRST and LAST in the [replay](relay_dates.py), selected after inspection. A tuple $(n,i,j,w)$ means that $w(a_i-b_j)$ on row n is positive by a delivered mark. Subtract the sum divided by $10^8$ from $P/173-W_k$ at k equal to 1 and 103 respectively. Each origin and the initial exceptional advance cancel. The reader verifies positive coefficients for every remaining price at the lower limit of z and positive slopes for 40's prices. Both window endpoints advance by fixed periods, so the bounds interpolate to every k. No purchase-wide simultaneity enters.

## A test made on each local clock

At 8 measure the interval from 1083 to 1088. At 23 use 874 to 876. Divide each interval by the elapsed duration on **that same clock** between the starts of its first and last such measurements, giving $u_k$ and $v_k$. Each denominator translated to 19's units exceeds $(102-1/173)P$. Both measured intervals fit in succession inside $W_k$. Thus

$$
 \boxed{u_k+v_k < 1/(173\cdot102-1)=1/17645}.
$$

This test is independent of both rate conversions for the relays. It uses their constancy. It requires neither matching periods between stations nor dates for the intervening issues.

Let K bound the ratio of largest to smallest gap within each relay's book over the tested block. There are 339 completed intakes per purchase at 8 and 309 at 23. A nonempty intake ends before the next issue because a funded receiver must spend on its next active turn. The numerator at 8 contains two gaps, its denominator $102\cdot339$. At 23 these counts are one and $102\cdot309$. Hence

$$
 K > (173-1/102)(2/339+1/309)>1.58 .
$$

Even 8 alone requires a ratio above 1.02. On the individual receipt clocks the selected intervals still contain two and one gaps, with 497 and 427 receipts per purchase. This gives the 1.10 bound. Uniform ticks of the corresponding kind therefore fail at one or both relays under this calibration. Positive but variable gaps, a more general endpoint rule or loss of stationarity change the test. No physical elapsed duration, optical trajectory or gravitational cause follows from the count alone.

## One test inside a purchase at 40

Compare rows 4 and 7. On all 104 purchases their signed books agree at both ends. Every mark at 19 agrees. At 40 **only the seventh mark** differs per purchase. On the first purchase the marks at receipts 6, 7 and 8 are $(123,123,126)$ and $(123,126,126)$ respectively. Add 198 to each after every purchase.

Measure the fractional date f of receipt 7 inside the interval from 6 to 8 on 40's own clock. The same assumptions on 19 and 40 force

$$
 \boxed{f_7-f_4>1/4}
$$

where the subscripts denote the row. This test needs no relay clock, interstation synchronization or equality of the two purchase periods.

Write $v_1,v_2$ for the durations without a jump at ending phases 1 and 2. Write $d_1,d_2$ for the extra duration for a jump of three in each phase. The respective pairs of gaps are $(v_1,v_2+d_2)$ and $(v_1+d_1,v_2)$. Put $B=v_1+d_1+v_2$. Each of $4d_1-B$ and $4d_2-B$ is positive. To check, subtract four times the sum of the signed comparisons in PREMIUM_1 or PREMIUM_2 divided by $10^9$ from the corresponding expression, in units normalized on row 1. The [integer check](relay_dates.py) verifies positive coefficients and slopes as for the window bound. Now

$$
 B(f_7-f_4)=(1-f_4)d_1+f_4 d_2 .
$$

The [period fit](WHOLE_HOLD.md) gives $f_4=37/767$ and $f_7=730/767$. Equal total periods only force $d_1=d_2$. A single jump changes the intermediate date even then. A duration set in advance from the history through receipt 6 at 40 with identical initialization gives equal first gaps instead and fails the premium test. An extra signal, a change in the price rule or a change in the rate assumptions can alter that conclusion. These predictions concern assigned durations. The records establish the mark change alone.

Run **python3 -IBS relay_dates.py**.
