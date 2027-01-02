# Can the work of moving a unit date a returning report?

**Level-indexed repair v0.1 · 2a and 2b · Complete Level 0.** The final law remains open. On the [settled openings](README.md) a change of priority can reverse which relay answers first, with the work contrast on each link unchanged. In these tests the two measurements cannot share a strictly monotone conversion with only additive waits at the endpoints. Below we allow extra delays for the intake slots and calculate exactly how much a clock would have to change to escape that test.

## 2a · Measure work separately

After settlement fund one named station at a time with 6,480 units. Clear each purchase on the same continuing bank. Count issues through one door at $u$ on the purchase at $v$ and call the result $T_{uv}$. The three doors agree on these purchases. For neighbours $u,v$ use

$$
x_{uv}=T_{uu}+T_{vv}-T_{uv}-T_{vu}.
$$

Each endpoint reads its own row. The two cross readings agree. In the [static calculation](../PROOF.md) $x$ is 6,480 times the work contrast. As an independent prediction from the supplied graph, solve $(3I-A)w=6480(e_u-e_v)$ with working adjacency $A$. Then $x_{uv}=w_u-w_v$. The comparison assumes the cost on the continuing bank applies to the earlier reporting experiment. The controller supplies locations and grants. They never enter the timing reconstruction.

On 63445 observer 21 alone used the [three local calibrations](PLAN.md) to read 4,202, 4,052 and 4,122 on the arms to 6, 32 and 22. Fixed directed delays at group closes force equal return durations there. A common cost or square-root cost conversion with zero waits fails. Distinct waits at each relay could still fit these three arms.

## 2b · Cancel the endpoint waits

On 63446 the [eight-link plan](RULER_PLAN.md) gave the following route and predictions. All eight costs agreed.

    stations     2    7    8   25   32   21   22   13   (2)
    next link 4212 4202 4202 4052 4052 4122 4202 4212

For each odd station its close at credit 3 pays both adjacent relays. Each relay receives both reports in one group ending at credit 3, except at 32 where the group ends at 2. Both replies reach the same close at credit 6 of their original sender. These sixteen arrows are present in the opening. This particular comparison needs no assumption of stationary delays elsewhere.

Let each sender subtract the interval through its following relay from that through its preceding relay. Sum over the senders. The measured difference is zero for any dates on these closes. Suppose each interval is $F(x)$ plus arbitrary terms for the sender's pair of marks and the relay's intermediate mark. Each such term cancels, even when it depends on the named mark. Each cost cancels too except for

$$
\Delta=F(4202)-F(4122).
$$

Thus any exact fit requires $\Delta=0$. Even a fit with error at most $\epsilon$ per interval requires $8\epsilon\ge |\Delta|$. No strictly monotone $F$ fits exactly. This test assumes both replies are dated at the close. A receiver can distinguish their individual receipts.

## 2a and 2b · Time each reply separately

The [four priority settings](PRIORITY_PLAN.md) on 63451 cross two switches. One interchanges the first two receipt slots at each odd sender. The other does the same at each even relay. Keep the third slot fixed. Settling each opening and continuing its bank gave the following data.

    stations     0    3    6   21   22   13   14   11   18   17    4    1    2    7    8    5   (0)
    next link 4212 4212 4202 4122 4202 4202 4212 4212 4202 4212 4212 4212 4212 4202 4212 4212

**One prediction failed.** The written list gives 4,202 on 3–6. All four banks and the independent rational calculation give 4,212. The written list would leave 4,212 against 4,122 in the alternating sum. The measured list gives 4,202 against 4,122 as predicted separately in the plan. [The reader](arrivals.py) checks the original miss explicitly.

Each odd station sends its third mark to both relays. Each relay receives it in slot 0 or 1, closes at 3 and sends its own third mark back. Each odd station gets both replies at credits 4 and 5. All 64 arms carried the two predicted marks. The two designated readers per replica reported 6,128 foreign credits in total, all matching the payment dependencies. The orders of named receipts changed. Every issue and receipt still matched the same contact ordinal, close and payload.

Use strictly increasing dates at each sender, in the units in which a proposed comparison is to hold. Write $d_i^s$ for the interval from credit 3 to the individual return receipt on link $i$ in setting $s$. Number the links from zero in route order. Define

$$
S_s=\sum_{i=0}^{15}(-1)^i d_i^s .
$$

With the odd switch off each preceding relay answers first, so $S_s<0$. Switching it on gives $S_s>0$. A fixed $F(x_i)$ plus separate additive terms for the two endpoints in each setting would require $S_s=\Delta$ in both cases. Even a nonmonotone response cannot do this. This argument uses only order within each sender and the common response premise.

## How much can the intake slots explain?

Allow each endpoint an additional stable table of corrections indexed by **both** slots, the sender's reply slot and the relay's intake slot. Each table may be different at each station. Let $\bar s$ reverse both switches. At each station the two incident links exchange slot pairs between $s$ and $\bar s$. Thus the slot terms cancel in $S_s+S_{\bar s}$. This works for each complementary pair separately. Arbitrary additive endpoint shifts can still vary between settings.

The smallest possible maximum error on an individual interval is exactly

$$
\epsilon_* = \max_{s}\frac{|S_s+S_{\bar s}-2\Delta|}{32}.
$$

The sum over 32 intervals proves the lower bound. To attain it, put the fee $(S_s-S_{\bar s})/32$ on the preceding slot pair at every sender and its negative on the following pair. Each preceding pair identifies one setting, so this is one stable table. Subtract the costs, fees and alternating residuals $(-1)^i(S_s+S_{\bar s}-2\Delta)/32$ from the readings. The remaining alternating sum vanishes. Set the first endpoint term to zero. Going round the ring, take each next term to be the remaining link value less the preceding term. Zero alternating sum makes the last equation close. This construction allows signed offsets. A nonnegative waiting time requirement could only raise the minimum.

Equality of the **sum** of the eight 4 to 5 increments in even one complementary pair forces $\Delta=0$ in an exact fit. Individual increments could change in opposite directions and still give this constraint. If the two sums agree within each complementary pair, $\epsilon_*=|\Delta|/16$. The actual credit counter gives $S_s=\pm8$. For illustration choose $F(x)=x/6480$ credits. [Exact arithmetic](precision.py) gives a minimum error of $1/1296$ credit. That conversion is supplied. Strict monotonicity alone gives no uniform positive error independent of scale. This particular margin lies below one whole credit. Rounding the predicted arrivals to whole credits can conceal it.

**A clock that escapes.** With the same illustrative conversion, keep the credit 3 to 4 increment at one. Increase the 4 to 5 increment from one to $1+1/324$ at every sender when the odd switch is on. The complementary sum becomes $2\Delta$ and the construction fits with zero error. This is a fitted alternative and carries no evidence of an actual rate change. The comparison needs an independent check of the short interval under a priority change. Waiting specific to an individual partner or a different signal also remains open. These reports do not establish optical distance, a gravitational response or proper time.
