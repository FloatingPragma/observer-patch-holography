# Can the mean bill identify the split?

**Yes, if two comparisons change the material frequencies in independent
directions.** The [single crossing](README.md) uses individual prices.
This second procedure uses averages. It also tests an unused price.
The four reports are simulated follow-ups to the [design](DESIGN.md).

## Obtain the reports

Use the same Level 3 source as the [resident replay](README.md). On the
complete chart retain every strict contact with two inside leaves and
two other outside neighbours. This gives 100–103 and 726–1049. At the
former vacancy call the words with labels 4 and 5 respectively U and L.
The former double has the opposite label. Both private coins contribute.
This sorting keeps its meaning when the larger charge changes sides.
A sort by absolute shift agrees only on the registered assignment.

On separate copies use [c1, c4 and c6](../../../SPEC.md#declared-construction)
and a continuing comparison program. Start with the strict vector.
In the blank, U, L basis the echo $J$ exchanges blank with that signed
vector and fixes its orthogonal complement. The other echo setting
reverses the sign on the complement. Let $u,v$ denote the weak responses,
$d=u+v$, and $\sigma$ be +1 for a vacancy at the inside end or −1 for
a double there. The three bridge readings are $F,F+\sigma u,F+\sigma v$.
Choose $F$ as the inside end's initial response plus the inside reader's
response. The other inside seat is vacant. Additional references for
absolute exterior balance lie beyond the bridge. Only the local factor
is calculated here. One cycle takes $n=1$ or 12 local record counts
followed by the echo, with matrix

$$ U_n=J\,\mathrm{diag}(\exp(-in E^2/K)), \quad K=108 $$

for these three readings $E$. The action control takes $K=216$.
Use the [first two jump probabilities](../bridge_line/README.md)
from L, rounded as in the bank, to set
$a=p_1/(4p_1-p_2)$. Mix ages 0, 1 and 2 of the strict vector with
weights $a,1-2a,a$. Start immediately or after seven additional cycles.

* Read the start on one cohort. On the others use no pulse, a colour
  visitor, or a label 5 visitor. The pulse represents exchanging the
  outside visitor with the vacant inside seat across the bridge, holding
  for one count and returning it before the echo. Use the relative phase
  $\exp[-i((E+q)^2-E^2)/K]$ of the excursion with shift $q$. Then take
  96 cycles. Even the no-pulse arm uses the booked echoes.
* At each stop report the two material frequencies $p_U,p_L$ and
  the mean price $W$ of exchanging the other outside visitor with
  the inside reader. Use inside label 0, 1 or 5, outside 5 if inside
  1 and outside 1 otherwise. For that bridge crossing use shift
  $r=q_{\rm out}-q_{\rm in}$ and price $[(E+r)^2-E^2]/18$.
  Compare unconditional means on matched copies.

[Run](run.py) · [Readings in units of $10^{-13}$](readings.json).
The 50 and 70 digit calculations return identical reports. A direct
comparison with the OW-23 precursor identified in the design gave a
maximum discrepancy of two final printed units in 972 values. That
optional check uses `--peer PATH`. The standalone replay needs no peer
file. Use `--manifest PATH` to verify the release and sphere hashes.

## Infer the response

With any common work scale $s$ and zero, subtracting prices eliminates
the opening. The [difference theorem](Price.lean) gives

$$\Delta W=g(u\,\Delta p_U+v\,\Delta p_L),\qquad g=2sr\sigma.$$

A live price change on one comparison and a second with
$\Delta W=\Delta p_L=0$, $\Delta p_U\ne0$ force $u=0$ exactly.
These are the readings at 726 with inside vacancy, one count, base
age and the standard settings.

| Report | $p_U$ | $p_L$ | $W$ |
|---|---:|---:|---:|
| Start | .2509749150883 | .2501084912266 | −.0278139415200 |
| No pulse | .2513453839075 | .2501084912266 | −.0278139415200 |
| Colour | .2578998494213 | .2450200823009 | −.0261178052114 |
| Label 5 | .2334563235541 | .2672185925830 | −.0335173086388 |

In all 72 comparisons the no-pulse change in $p_U$ is at least
.0003704688192 in magnitude. The other two changes are at most one
printed unit. Full stationarity would freeze all three readings.

Use [integer arithmetic](infer.py) on the rounded reports. Take the
changes to no pulse and colour from start as the rows of the population
matrix $M$. Write $D=\det M$. Replacing column one or two by the price
changes gives $A=guD$ or $B=gvD$. Then $u/d=A/(A+B)$. Predict the
last price change from its measured populations by
$(A\Delta p_U+B\Delta p_L)/D$. Also repeat with no pulse as origin,
both visitors as inputs and the start price reserved.

Allow one final unit of absolute error on each printed input. For a
determinant with entries $m_i$ uncertain by $e=2$ units, the error is
bounded by $e\sum_i |m_i|+2e^2$ in squared units by expansion.
Use the sum of the bounds on $A,B$ for their sum. Reject any interval
containing zero for either denominator. These are reporting bounds,
with no sampling error model.

| Origin | Lower bound on printed $\lvert D\rvert$ | Upper bound on $\lvert u/d\rvert$ | Maximum omitted price error below |
|---|---:|---:|---:|
| Start | $5.4778\times10^{-7}$ | $2.16\times10^{-9}$ | $6.74\times10^{-13}$ |
| No pulse | $2.3658\times10^{-9}$ | $5.97\times10^{-7}$ | $1.913\times10^{-8}$ |

All 144 omitted prices pass the propagated error test. Controls
recover $1/4,1/3,-1/2,1$. Equal halves give a singular inversion.
With the same apparatus this degeneracy differs from the observed
full rank. Setting $u/d=3/2$ with background $9/4$ on the 726 vacancy
test reproduces the jumps and unpulsed material frequencies but changes
the no-pulse price by about −.0001852344095.

A hidden surcharge of $-gu$ for U and $+gu$ for L makes every
comparison, including the unused price, imitate $u=0$ at the same
populations. The [surcharge identity](Price.lean) shows why common
calibration matters. Finally, the registered response enters the
phases and the final price. Recovering it does not explain its origin.
