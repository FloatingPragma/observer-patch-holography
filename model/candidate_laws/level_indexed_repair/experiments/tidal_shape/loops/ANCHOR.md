# One early interval at 12 would fix six later ones

**2a and 2b · OW-27.** In the [original twelve-buyer experiment](SOURCE.md)
on B, let X be 27, Y be 12 and Z be 25. Use their own receipt
numbers. The three journals identify two earlier exchanges with
the same sequence of local actions. **If handling and travel
repeat**, the observers can compare units and use one earlier
interval at Y to predict six later intervals there. Counting
every receipt as an equal duration fails this test.

There is a second way to state the missing measurement. Given
calibrated event differences at the other stations and reciprocal
travel on a route around Y, the missing quantity is the difference
in travel times to Y from Z and X. Even all 241 active journals
together allow this difference to vary.

## Which earlier measurement?

Use bounded Level 202, seed 1477, q97. After the release from
7, observer 18 counts 57. Copy the settled preparation B and
give seven units to each of the twelve buyers. The [record
reader](anchor.py) matches directed payments by occurrence,
including 74 between X and Y and 67 between Y and Z. In each
row follow the indicated receipt at X to its next payment to
Y, then the first payment from Y to Z and the first reply to Y.

| Round | X starts | Y hears X | Z hears Y | Last Z receipt before reply | Y hears Z | Y pays 5 before Z | Z pays 42 after its last receipt before Y |
|---|---:|---:|---:|---:|---:|---|---|
| 11 | 133 | 184 | 126 | 126 | 186 | yes | yes |
| 17 | 149 | 200 | 138 | 138 | 202 | yes | yes |
| 27 | 176 | 226 | 159 | 159 | 228 | yes | yes |
| 33 | 194 | 244 | 174 | 175 | 245 | yes | no |
| 34 | 198 | 247 | 177 | 177 | 248 | no | yes |
| 35 | 201 | 250 | 179 | 181 | 251 | no | no |
| 36 | 203 | 253 | 182 | 183 | 254 | no | no |
| 37 | 206 | 256 | 185 | 186 | 257 | no | no |

Write $X_i,Y_j,Z_k$ for proposed readings of the respective
clocks. Each may have its own origin and unit. Assume constant
positive conversion factors $s_Y,s_Z$ into X units on this
domain. Allow every directed contact its own fixed travel time.
For each destination assume the delay from the last local receipt
to an issue repeats for the same incoming peer and ordered list
of intervening issues. These assumptions can fail if the earlier
history or load matters.

At X133 and X149 the receipt is from 46 and X pays Y immediately
next in its book. At Y184 and Y200 the receipt is from X and
Y pays 5 then Z. Subtract the two transmissions on each leg.

$$
 s_Y=\frac{X_{149}-X_{133}}{Y_{200}-Y_{184}},\qquad
 s_Z=\frac{X_{149}-X_{133}}{Z_{138}-Z_{126}} .
$$

Both denominators are strictly positive. At Z126, Z138 and Z159
the incoming peer is Y and the payment to 42 precedes the reply.
Hence the Y span $A=Y_{186}-Y_{184}$ predicts both
$Y_{202}-Y_{200}$ and $Y_{228}-Y_{226}$ by equality. This uses
the return to Y from Z, even when Y has already paid X.

Write $D_y$ for the span from Y hearing X at $y$ to Y hearing Z
on each of the last six rows. The [corrected returns at X](../../../openRSI/switch/RETURNS.md#one-clock-predicts-four-held-intervals-on-the-other)
obey $R_y=C+s_YD_y$. Their five controls cancel the differences
in handling at X and in Y’s response to X. Thus

$$
 C=R_{226}-s_Y A>0,\qquad D_y=A+(R_y-R_{226})/s_Y .
$$

This requires Y’s clock readings at **184, 186 and 200**,
X’s specified receipt intervals and the matching words.
No later Y duration enters. Three additional tests need no
measurement of $A$. Put $W(a,b)=s_Z(Z_b-Z_a)$. The identical
handling columns on the final three rows and the cancellation
between the two pairs of columns on the other rows give

$$
\begin{aligned}
 R_{250}-R_{253}&=W(179,181)-W(182,183),\\
 R_{256}-R_{253}&=W(185,186)-W(182,183),\\
 R_{244}-R_{253}-R_{226}+R_{247}&=W(174,175)-W(182,183).
\end{aligned}
$$

For one unit per receipt, $s_Y=1$, $s_Z=4/3$, $C=-1$.
The three left sides minus right sides are $-4/3,0,1$.
So the measured words reject this combination of clock and
handling assumptions. These numbers are exact tests of a proposed
reading convention. They do not measure gravitational time dilation.

## The two exchanges that isolate a waiting cost

Write + for hearing a peer and − for paying one. Compare the
complete sequences on rounds 35 and 36.

| Observer | Round 35 | Round 36 |
|---|---|---|
| X | +46 −12 −44 +12 | +46 −12 +12 |
| Y | +27 −25 +25 −27 | +27 −25 +25 −27 |
| Z | +12 −42 +10 +42 −12 | +12 −42 +42 −12 |

Suppose each local entry has a positive duration depending only
on observer, sign and peer. Price an interval by the entries
after its start through its endpoint, converting to X units.
Y spends the same duration from issuing to Z until its return.
Z spends the price of +10 more on the first turnaround. Thus
the two travel legs together on Y–Z must take **that much longer
on round 36**. On X–Y, the two legs together must take the price
of X’s −44 longer **on round 35**. This excludes fixed travel
sums for this clock family, for any positive prices. History
dependence or unresolved waits remain alternatives.

## A comparison outside Y

Take the route X → 44 → 67 → 42 → Z and its reverse.
Choose one matched transfer per directed link, here the first
after the cut. For a target row start at X’s actual issue to
Y and finish at Z’s actual reply to Y. Add signed local intervals
from the start to the first route issue, from each route receipt
to the next route issue, and from the last receipt to the finish.
Call this sum $F$. For $B$ go backwards, starting at the finish
and using transfers on the reverse route. These are comparisons
of identified events. No single message traverses the entire route.
The observers need calibrated **issue and receipt** differences
in compatible units. Time origins cancel.

Let $T_+,T_-$ be the travel sums on the two routes and $d_{ZY},d_{XY}$
the final inbound delays. Telescoping the signed intervals gives

$$
 s_Y D_y=(F-B)/2+(T_+-T_-)/2+d_{ZY}-d_{XY}.
$$

If the route sums agree, only the inbound difference remains.
With independent bounds on $|T_+-T_-|$ and the inbound difference,
take half the first bound plus the second as the travel uncertainty
about $(F-B)/2$. Add half the sum of both local interval error
budgets. Propagate the positive interval for $s_Y$ through division.
For the earlier method use the same interval arithmetic on the
ratios and corrected returns, keeping the shared readings together.
An unresolved denominator prevents calibration.

## Why the extra comparison matters

The [full payment check](bypass.py) constructs two assignments
of dates to the **same** 9,639 signed entries. It verifies every
local order and all 4,817 internal payments. Five sink issues
have no receiving observer. The first assignment gives all
internal transfers duration four in arbitrary comparison units.
The second increases only the reciprocal Y–Z duration to five.
At Y move every issue to Z one unit earlier and every receipt
from Z one later. All dates elsewhere stay fixed. The two local
handling costs that change do so consistently. The replay checks
the specified handling groups, strict order and both prediction
methods.

| Assignment | Early span at Y | Six later Y spans in table order |
|---|---:|---|
| Equal delays | 28 | 28, 24, 24, 36, 32, 32 |
| Y–Z one longer | 29 | 29, 25, 25, 37, 33, 33 |

For these constructed exterior readings the **exact interval**
of possible inbound differences $e=d_{ZY}-d_{XY}$ under constant
reciprocal travel is $(-4,4)$. To see necessity, use the route
around Y to compare the two exterior receptions of a pair of
Y issues. Write their dates in compared units as $u$ at X and
$v$ at Z. If Y paid Z first then $e>v-u$. If Y paid X first
the inequality reverses. All such pairs give $-4<e<28$.
Similarly, if Y heard X first and the two corresponding exterior
issue dates were $a$ at X and $b$ at Z, then $e>a-b$.
Both arrival orders together give $-24<e<4$. Only differences
measured via the route enter these bounds.

For sufficiency, replace the unit change in the second assignment
by $e$. The replay verifies all linear equalities and weak order
and positivity conditions at both endpoints, and strict conditions
at zero. Interpolation gives every interior value. The endpoints
are excluded by the strict comparisons. The six predictions
therefore move **together** by any amount in this interval.
The numerical limits belong to these synthetic exterior durations.

### One gap between two issues

On round 11, just after Y184, Y pays 5, then Z, then X. Let $g$
be the time between those last two issues, expressed in X units.
The two exterior receptions satisfy $v-u=e-g$. Thus

$$
 e=(v-u)+g,\qquad s_Y A=(b-a)+(v-u)+g ,
$$

where $a,b$ are the exterior issues reaching Y184 and Y186.
Use the bypass for both exterior differences. This test suggested
by OpenRSI needs no Y receipt **duration** if $g$ is measured
in comparable units. On the two assignments it is four and five.
The replay checks both rounds 11 and 17. Converting the six
predictions to Y units still needs a rate comparison.
An error in $g$ transfers one for one to $s_Y A$. Each bypass
comparison adds its own local errors and half its route imbalance.
If travel time to Y differs from the matched outward time, add
the error in the difference of the two leg asymmetries.

Even knowing both link travel times in the three-book comparison
alone leaves a freedom. Translate all Z dates and both ends
of all Y–Z transfers together by a small amount. This preserves
both travel times and all X and Z local intervals. It increases
the launch cost at Y to Z and decreases Y’s response cost to X
after hearing Z. The earlier span detects this shift. Extending
this second translation with fixed times around the bypass
would need a separate check.

Run **python3 -IBS anchor.py** and **python3 -IBS bypass.py**.
The clocks in the controls are constructed examples on the
[archived words](source.json.gz). The law gives the orders,
matching events and cancellations available to the observers.
An independent duration spanning the two incoming peers or
the calibrated exterior comparison remains open.
