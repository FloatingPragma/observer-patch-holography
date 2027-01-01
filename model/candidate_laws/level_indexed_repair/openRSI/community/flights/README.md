# Can one echo in A replace the rare wait in B?

**2a and 2b · Bounded Level 202, q97, seed 1477.** Yes, if the two flights between 12 and 27 have the same **sum** in both trials. There is also a test of this calibration. If 27 gives the same duration to seven specified local intervals, 12 must wait **longer** before its first payment after receipt 230 in A than after 239 in B. Two complete timing assignments reverse that comparison when the flight sum can vary.

Use the [three preparations](../../../experiments/tidal_shape/loops/SOURCE.md) at grants A, B, C on copies after 18's receipt 57. Give the same twelve buyers seven units each. Match issues and receipts by directed payment ordinal since the cut. Keep every issue and receipt through settlement. As in [IMMEDIATE](../../switch/IMMEDIATE.md), write $Y=12$, $X=27$, $Z=25$, $U=5$. Assume strictly increasing local dates, comparable durations and positive issue-to-receipt flight times, constant per directed link within each trial. All origins are free. No wait at Y is assumed to repeat.

## Two waits determine six receipt intervals

Write $w_{j,T}$ for Y's wait from receipt $j$ to its next entry, an issue here. Let $E_{n,T}$ be X's interval from issue $n$ to Y to receipt of payment $n$ from Y. Let $R_T$ be the sum of the two flight times between X and Y. These are the actual event matches.

| Trial | $n$ | X issues after receipt | Y hears at | Y pays X | X hears at |
|---|---:|---:|---:|---|---:|
| A | 28 | 179 | 230 | immediately next | 180 |
| B | 27 | 176 | 226 | immediately after 228 | 177 |
| B | 28 | 179 | 230 | second issue after 230 | 180 |

Thus $E_{28,A}=R_A+w_{230,A}$. In B let $h$ be Y's receipt interval 226 to 228 and $c$ the gap between the issues to Z and X after 230. With $\Delta R=R_A-R_B$,

$$
\begin{aligned}
 h&=E_{27,B}-E_{28,A}+w_{230,A}-w_{228,B}+\Delta R,\\
 c&=E_{28,B}-E_{28,A}+w_{230,A}-w_{230,B}+\Delta R.
\end{aligned}
$$

With $\Delta R=0$, the first wait contrast and X's two intervals give $h$. The [six-interval identity](../../switch/IMMEDIATE.md#the-six-intervals) transfers this to Y's 244–245, 247–248, 250–251, 253–254 and 256–257 using X's and Z's issue intervals. This avoids measuring B's unique wait at 231 by adding an A comparison. Any uncertainty in the round-trip change passes through one for one. No split into individual flight times is needed.

## A comparison at Y alone

For X's payments 28–31 in A and 29–31 in B the return immediately follows the issue **at X**. In each case X's nine local symbols ending on that return are `123045123`. If these seven X intervals tie and $\Delta R=0$, every interval spent at Y from hearing X to paying X must tie too. In A, paying X is Y's next entry. In B, Y pays another observer first. Hence

$$
 w_{230,A}=w_{232,A}=w_{235,A}=w_{238,A}
 > \max(w_{233,B},w_{236,B},w_{239,B}).
$$

Independent measurements can test this on Y's clock. Equal receipt counts alone do not measure the waits.

## Why test nine symbols?

Consider candidate clocks at U, X and Z. Each charges a positive duration to the gap ending on **each** local entry, determined by its last $k$ slot symbols including that entry, truncated at the purchase. Symbols 0–2 mark issues and 3–5 mark receipts in the [archived local words](../../../experiments/tidal_shape/loops/source.json.gz). Each station can use its own table, fixed across trials. Y needs only order. **Four symbols suffice and are necessary if flights can change between trials. Nine suffice and are necessary if just $R_A=R_B$ is required.**

For the lower bounds use zero-based local entry indices since purchase, counting both kinds of entry. The following rows are in Y order. The arrow gives the direction of payment. The index next to a letter is local to that observer.

| Trial | Four matched events at Y |
|---|---|
| A | $Y177\to X175,\ Z142\to Y179,\ Z148\to Y182,\ X180\to Y183$ |
| B | $Y177\to Z137,\ Y178\to X175,\ X180\to Y181,\ Y183\to Z143$ |

Write $x_T$ for X's interval 175–180 and $z_A,z_B$ for Z's intervals 142–148 and 137–143. The outer pair encloses the inner pair strictly. Each same-direction pair cancels its flight time, giving

$$
 x_A+R_A>z_A,\qquad z_B>x_B+R_B.
$$

At nine symbols the X intervals have identical lists of prices. The Z lists agree up to permutation except for one replacement, `204132504` in A becoming `504132504` in B. Thus $D+\Delta R>0$ where $D$ is the second Z price minus the first. At eight or fewer symbols $D=0$ and $R_A>R_B$ is forced.

At nine with $\Delta R=0$, $D>0$. In A, Z's four issues immediately preceding receipts 170, 173, 176 and 179 each go to Y. The return comes from Y. The first gap has the first price and the next three the second. Subtract the same Z round trip from each. **Y must take equally long for the last three replies, strictly longer than for the first.** Their Y endpoints in receipt counts are 239→239, 241→242, 245→245 and 248→248. The second reply includes intervening entries.

For the four-symbol bound, in A alone Y pays U at entries 178, 185, 190 and hears Z at 179, 182, 191. Thus U's receipt interval 177–183 exceeds Z's issue interval 142–148 and U's 183–189 falls short of Z's 148–154. At three symbols each station repeats its own list of charges. At four, Z still repeats, so U must price `5041` above `3041`.

One earlier [outbound-only control](../../switch/ISSUES.md#a-control-with-one-extra-price) illustrates the force of adding reverse flights. B's issues to X at Y142 and Y214 enclose arrivals from Z at Y144 and Y213. The control gives 105 on X versus 112 on Z, in the wrong order.

## Exact controls and a sharper bound for one family

Use four symbols with a single optional exceptional price at Z for `204132504`. In this family $D$ is the ordinary `2504` price minus the exception. Let $g_{T,i}$ be Y's gap from entry $i$ to $i+1$ and $p_U$ a U price. The [replay](check.py) checks the signed coefficients of the exact identity

$$
 D+\Delta R=R_{U,B}+p_U(1245)+p_U(2450)
 +\sum_{i\in\{171,178,182\}}g_{A,i}
 +\sum_{i\in\{163,169,177,181,182\}}g_{B,i}.
$$

Here $R_{U,B}$ is the U–Y round trip. To reproduce the cancellation, express each Y issue date as its recipient's cumulative price plus a free offset per station and trial. For a Y receipt use the matching payer's cumulative price plus the same offset and that station's round trip. Sum the eight differences. If all eleven terms on the right are at least one unit, the lower bound 11 is attained either way.

| Supplied assignment | Z exception / ordinary | $R_A,R_B$ | Y waits A230, B239 | Y's four Z replies |
|---|---|---|---|---|
| Fixed flights | 5 / 16 | 1, 1 | 15, 9 | 4, 15, 15, 15 |
| Varying flights | 16 / 16 | 12, 1 | 4, 9 | 15, 15, 15, 15 |

All B dates and all X intervals agree between assignments. [Prices and offsets](prices.json) are in sixths. Each pair is the offset above and the round trip, split equally in the construction. Every other flight off Y's three links takes 1/120. The replay assigns issue dates in dependency order, enforcing strict local order and all priced dates across the 241 books per trial. There are 14,534 issues and 14,519 matched receipts across A, B, C. Fifteen issues go to the sink.

Run `python3 -IBS check.py` here. These assignments prove compatibility. The records establish event matches and order. Measuring the durations or deriving the transferred round trip remains open, as does any interpretation as a gravitational response.
