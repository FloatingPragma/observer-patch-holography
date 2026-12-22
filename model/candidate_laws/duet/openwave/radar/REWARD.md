# Can two clocks predict who can pay?

**Homes 0 and 6 predict all 34 spending limits from the difference
of two forecast scores.** Their combined expected score gains .88636
on a loop that restores both balances. When both homes can pay,
using the same forecast to guess the next payer loses to a fair
guess at every unequal balance.

[Calculation](reward.py) · [Duet](../../SPEC.md) ·
[Pair work and its ambiguity](PARTITION.md)

## 2a · Give every wait a place

On the complete L0 sphere start with all loads single, blank edges,
upper hands $e_4$ and reserve 7 everywhere. Offer a half transfer
on 0–6. Repeat the specified direction until both answer ready on
the same question. Include every wait. For each new transfer start
two counts. Each home counts its questions **through its own first
ready answer**, including that answer. Its later questions in the
same transfer earn no score. Each ready answer gives a clock
tick, including those after the first.

Write $r,s$ for the two next-question ready probabilities, measured
on matched copies. On an upper hand each reply preserves the ray
up to a scalar. Until joint approval no price changes. The counts
have geometric distributions with means $u=1/r,\ v=1/s$. Approval has
probability $rs$ per attempt. Neither count is censored because
joint approval requires both first answers to have occurred. The
checker enumerates both directions and all four readiness pairs
before summing the waits by this argument. It computes branch
probabilities, with no finite sample of draws.

Forecast the owner of a counted question before either count is
revealed. Use one fraction $p$ for home 0 and $1-p$ for 6. A
question earns $h(z)=1-\sqrt{(1-z)/z}$ at the fraction assigned to
its owner. A fair forecast earns zero. The expected total per
transfer is

$$
u+v-u\sqrt{(1-p)/p}-v\sqrt{p/(1-p)}.
$$

The two subtracted terms have product $uv$, so the unique maximum
has $p=u/(u+v)$. At this forecast the respective expected scores are

$$
A=u-\sqrt{uv},\qquad B=v-\sqrt{uv}.
$$

This weights every counted question equally. Sampling one question
uniformly per completed transfer would change the target.

## 2a · Predict the last affordable half

Have 6 pay eight halves to 0, then 0 pay sixteen to 6, then 6 pay
eight to 0. These are actual [reserve transfers](../../candidate.py)
with supplied addresses. On a fresh copy of the centre, count eight
payments from 0 before the first approved empty reply. On a second
copy transfer one half 0→6. The recipient gives
$\beta=2\log(s_{\rm before}/s_{\rm after})=.0625$.

Use the common exponential response of upper hands. With $G$ the
central value of $u$, a shift to reserves $7+d,7-d$ gives
$u=G e^{\beta d}$ and $v=G e^{-\beta d}$. The decoder uses no
reserve label or count of the transfers along the loop. It uses
the two calibrated **expected** scores. Its prediction in halves is

$$
\hat d=\frac{1}{\beta}\operatorname{asinh}\frac{A-B}{2G},
\qquad (K_0,K_6)=(8+2\hat d,8-2\hat d).
$$

Test each of the 17 distinct pairs on separate copies. Ask each
home in turn to pay until its first approved empty reply. All 34
counts agree. The next approved request succeeds exactly when its
donor has $K>0$. At the two extremes only one direction can pay.
Reversing the score difference misses all four of those decisions.
The joint approval probability stays .57825187 throughout.

**Resolution.** All required ready probabilities exceed $a=.59$.
Suppose each is known within $\epsilon=10^{-4}$. The slope error
is at most $L=-4\log(1-\epsilon/a)$. The argument of the inverse
hyperbolic sine is $r_{\rm centre}(1/r-1/s)/2$. Its error is at
most $E=\epsilon(1+1/a)/(a-\epsilon)$ by bounding the change of
the centre factor and the two reciprocals separately. The inverse
function has slope at most one. Since $|d|\le4$, the error in $d$
is at most $(E+4L)/(\beta-L)<.052$. Rounding each predicted
capacity to the nearest half-unit count therefore suffices.

## 2a · Change the target to the actual payer

On independent copies use a fresh fair direction on every reserve
offer at this pair. In all 15 cases with both donors funded, each
direction pays with probability $rs/2$ per offer. Given payment,
the same forecast $p$ earns

$$
\tfrac12[h(p)+h(1-p)]=1-\cosh(\beta d).
$$

At $d=3.5$ the forecast for home 0 is .60766. The gain for all
counted questions is +.06318 per transfer. The gain for predicting
the one payer is −.02402 per payment. Both readings can be scored
on the same offers up to and including payment.

## 1 · What the loop rules out

The expected total $A+B=(\sqrt u-\sqrt v)^2$ is positive away from
equal prices. Summing it over the 32 transfers gives .88636284.
Both endpoints return to their original capacity and ready
probability. The load and seam records stay fixed. Clock readings
and journals advance. The combined score cannot be an additive
change in available reserve on this experiment.

Conversely, use equal starting prices of 7 and give 0 a double.
At 6 put a single or a vacancy. Use setting 0 on 0–6 with both
ready, work label 0 and phase 4 on each new single. These positive
branches keep both hands upper. The combined score is zero both
before and after in each case. The [clock bill](PARTITION.md)
$-\log[(u'v')/(uv)]/\beta$ gives +1 for the ordinary move and −1
for cancellation. The product ratio measures the total price
change. At fixed total the score difference measures the split.

The calibration assumes a common price response, a fixed supply
and an independent spending reference. It gives no absolute
inertial mass. The alternative assignments in [the pair
test](PARTITION.md) preserve every reading here. The score test
concerns Duet on these preparations.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.reward
~~~
