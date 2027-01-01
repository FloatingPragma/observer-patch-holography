# A clock at 215 tests two calendars

**2a and 2b · bounded Level 202 · q97 · seed 1477.** Suppose 215 has a regular tick each time it receives from 170 and also when it pays 170 back on its very next entry. Then the gap ratio at 170 is **strictly between 1 and 6**. That excludes $13/2$. The four-prefix dates fit these three stops and their three partners at 131. They fail on earlier pulses of the same trains, even before the final comparison.

[Exact replay](neighbour.py) · [Six purchases and the two calendars](ELEVEN.md#two-calendars-on-exactly-the-same-books) · [Delayed payments](WAITING.md)

## Which readings enter

Use 27, 50 and 71 with the additional grant at 168 on each opening and both menus. Keep the same purchase boundary. After that cut number each of these trains from one.

* At 170, $B_j$ is receipt $j$ from 135.
* At 131, $A_i$ is receipt $i$ from 170.
* At 215, retain receipts from 170 and issues to 170 immediately following such receipts. Call each retained entry a tick $C_k$. The first nine ticks are signed entries 1, 5, 6, 9, 11, 12, 13, 19 and 21. The issue at 18 follows a different payer and does not count.

This choice at 215 was **retrospective**. The books establish the events and their order. Regularity would mean equal gaps on an independently calibrated local clock at 215, with a constant positive conversion of units on this purchase. No arrival time, time to handle a payment or signal speed is assumed fixed. The rule selecting ticks does not establish their regularity.

## Sharp windows from order

The two numbers in a window give the last C tick known to precede the pulse and the first known to follow it. Both inequalities are strict. We require strictly increasing dates for comparable retained events. These order tests impose no equal-delay equations from the other calendar. The replay propagates the past of each selected event through the signed histories, including paths outside the three observers. A local entry follows the preceding one and each receipt follows its issue of the same directed ordinal.

| Pulse at 170 | Credit | Window | Pulse at 131 | Credit | Window |
|---|---:|---|---|---:|---|
| $B_2$ | 20 | $(1,2)$ | $A_1$ | 29 | $(1,4)$ |
| $B_3$ | 23 | $(3,4)$ | $A_2$ | 31 | $(3,5)$ |
| $B_8$ | 35 | $(7,9)$ | $A_6$ | 46 | $(7,10)$ |

Read dates in regular C periods, with $C_k$ dated $k$. The first B gap lies between 1 and 3 and the second between 3 and 6. The ratio is in $(1,6)$. The lower endpoint can be approached by moving the three dates toward $(1,4,7)$ from inside the windows. The upper endpoint uses $(2,3,9)$. The A ratio alone ranges from just above $1/2$ to arbitrarily large values. Its first two windows overlap. These are individual bounds. When imposing both triples also enforce the recorded order $B_2 < A_1 < B_3 < A_2 < B_8 < A_6$. Any assignment respecting the induced order extends to the full finite history by inserting undated entries in order between dated bounds.

**How much variation permits $13/2$?** Let $g_1,g_2$ be the two B gaps. Even with irregular ticks,

$$
g_1>C_3-C_2,\qquad g_2<C_9-C_3.
$$

For $g_2/g_1=13/2$ the six periods after $C_3$ must average more than $13/12$ times the period just before it. If every period lies in $T(1\pm h)$ for some $T>0$, then $6(1+h)/(1-h)>13/2$ for $h<1$. Thus **$h>1/25$**. This threshold is sharp for the ratio alone. Take the short period $T(1-h)$ before $C_3$ and the next six at $T(1+h)$ for $h$ just above $1/25$. Put $B_2$ just before $C_2$, $B_3$ just after $C_3$ and $B_8=B_3+(13/2)g_1$. For sufficiently small offsets the last date lies inside $(C_7,C_9)$. The A dates may follow the B dates by one common small positive amount. This does not check the remaining [delay equations](WAITING.md).

## Intervening pulses decide the test

Use the [four-prefix calendar](ELEVEN.md#two-calendars-on-exactly-the-same-books) with increments 46 and 40. At each pulse count the signed prefixes at 77, 106, 50 and 71 in its past. With those lengths $X$, put $f=12(X_1+X_2)+30(X_3+X_4)$. The proposed dates are $105+46(i-1)+f$ at $A_i$ and $40j+f$ at $B_j$.

The B dates in the table are 1904, 2712 and 6980. The A dates are 1929, 2743 and 6995. Together they permit a regular C period exactly in $(2134/3,808)$. Necessity follows from the two inequalities above using gaps 808 and 4268. The window check below gives sufficiency. For instance $C_k=410+750k$ respects every comparison among these six pulses and all twenty ticks.

**The earlier contradiction uses only 170 and 215 once the dates are proposed.** The order gives $B_2<C_2<C_3<B_3$ and $C_3<B_3<B_5<C_5$. The first comparison requires a period below 808. The proposed $B_5=4562$ requires two periods to exceed $4562-2712=1850$, hence one period above 925. These readings precede $B_8$. They can be compared when the records are disclosed. The proof makes no claim that the observers already had all four prefixes live. Changing the A increment to 48 preserves both the six-stop fit and the contradiction.

## Check on all 17 A and 20 B dates

How irregular must the twenty C ticks be to fit the complete calendar with increment 46? Let $M$ and $m$ be the greatest and least C periods. Each row gives strict sharp bounds, in the proposed date units. The last column gives the infimum of $h$ when the reference period $T$ is free.

| Buyers | Opening | $M$ must exceed | $m$ must be below | Infimum of $h$ |
|---:|---|---:|---:|---:|
| 10 | A or C | $1877/2$ | 433 | $1011/2743$ |
| 10 | B | $1967/2$ | 163 | $1641/2293$ |
| 11 | A or C | 925 | 433 | $246/679$ |
| 11 | B | 925 | 163 | $381/544$ |

In every row $B_5<C_5<C_6<A_4$. The predicted $A_4$ is 4995 or 4725, giving the short period bound. On the ten-buyer menu $C_6<A_4<B_{12}<C_{12}$ with $B_{12}=10626$ gives the long period bound over six ticks.

**Exact test.** First check the order among all assigned pulses. For tick $i$ let $L_i$ be the latest date of an assigned predecessor and $U_i$ the earliest date of an assigned successor. Missing endpoints are unbounded. For a proposed allowed period interval $[m,M]$, $0<m\le M$, every $i<j$ requires

$$
L_j-U_i < (j-i)M,\qquad (j-i)m < U_j-L_i .
$$

These checks suffice. Start with the open window for the first tick. To reach the next, add $[m,M]$ to the current interval and intersect with the next open window. At step $j$ the lower limits are $L_i+(j-i)m$ and the upper limits $U_i+(j-i)M$ for $i\le j$. Comparing any lower with any upper follows from the pair inequalities, $L_i<U_i$ and $m\le M$. Thus every surviving date can be reached. For the two strict bounds $M>M_0$ and $m<m_0$ the infimum in the table is $(M_0-m_0)/(M_0+m_0)$.

Run `python3 -IBS neighbour.py` here. The replay checks the archived books, including the causal paths through other observers. It supplies no independent measurement of the periods at 215. Such a measurement would test the calendars without assuming the delays they predict.
