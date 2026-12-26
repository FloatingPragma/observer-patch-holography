# Can partners keep both hands running?

**Yes, by changing which signs they record.** The partners compare fresh references and use the result to wait or advance. The old average action fixes the new turn. All 38,400 contact histories reach the detector. From just the two final answers per contact, the reader estimated a seven-advance share of .3814 on the larger chart. Opening the logs gave .3938.

Experimental Janus Balance. Janus is the reference candidate and the final law is unknown. This tests a local count for OPH-09. It does not measure proper duration.

[Plan](WAIT_PLAN.md) · [Local rule](waiting.py) · [Blind reader](wait_reader.py) · [Second implementation](wait_replay.py) · [Full counts](wait.json) · [Tests](test_wait.py)

## 1 · What is forced by the old measurement?

The [first experiment](ECHO.md) lost most histories. The [obstruction](RECOVERY.md) concerns measurements that distinguish possible inputs. Drop that requirement on the intervening reports. Retain the **average** spatial response $L$ when the old product is hidden. In the [local instrument](PROOF.md) the two outcomes on $v$ give

$$
\sum_{s=\pm1}\frac{1+sM\cdot v}{2}\frac{Lv+sM}{1+sM\cdot v}=Lv .
$$

Require an input-independent choice between waiting and applying one proper rotation $V$. Both must leave the full response available. Write $L=(1-p)I+pV$. On the transverse plane $L=C I+J$ with $J$ skew and $L^*L=(1-d)I$. Since $L\ne I$, imposing $V^*V=I$ gives the unique choice

$$
p=1-\frac{d}{2(1-C)}=\frac{3+g}{4},\qquad
V=I+\frac{L-I}{p},\qquad g=1/\sqrt5.
$$

It fixes $M$ and is a direct rotation because the transverse action is a scalar plus a skew matrix. The reverse gives $V^{-1}$. These identities hold at each appointed frame, before the next choice is made. Neither the old conditional sign table nor a whole sequence chosen by the old signs is preserved.

**Where the choice comes from.** On each contact, both ends ask the ordinary port 0 against 1 question. Each receives the other's two signs and confirmed product. If the first signs agree, advance. Otherwise advance just when the sender with positive first sign reported a positive product. An antipodal private pole reverses both signs without changing the product, so the first sign is fair and independent of that product. For independent preparations the two cases give $1/2+(1+g)/4=p$. The [check](test_wait.py) also sums over every pair of private poles. Neither end receives a random instruction from a common controller.

A contact keeps one response at each end, initialized at port 1. The lower address carries X, the higher Y. The first advance uses $V$. The next uses $U V^{-1} U^{-1}$ in the common chart, for $U$ advancing the ring around 0 by one place for X and two for Y. Repeat from the first direction. A wait leaves both response and direction unchanged. The reference contacts, arms, arithmetic, frame orders, activation policy, opening and challenge opportunities are design choices. The probability and the rotation follow within that class.

The [service](waiting.py) updates each end from the reports it sent and received. A response and the direction of its next turn suffice in addition to the ordinary books. There is no count table or phase read from the scheduler. The same earlier pages always determine the same next replies. Passive copies, coverage and final delivery use the [ordinary service](../../janus_exchange/law.py).

### Are the two rates independent?

One completed cycle has action $U V^{-1} U^{-1} V$. Using the [six-axis trace](ECHO.md), twice the cosine of its angle is

$$
t_X=(-126+48\sqrt5)/121,\qquad
t_Y=(-158-32\sqrt5)/121 .
$$

Their norms over the rationals are $36/121$ and $164/121$. The discriminants $t_i^2-4$ have norms $16384/14641$ and $20480/14641$. As in the [earlier proof](ECHO.md), the first two norms exclude roots of unity and the quotient of discriminant norms is a nonsquare. The phase factors have no nontrivial integer relation. This concerns completed pairs of advances. An odd extra advance acts on both hands by $V$ and must be treated separately.

## 2a · Reading a distribution from just two answers

Hide the addresses, seeds and all prior pages. At the challenge each end independently draws one of the six axes and reports a sign. Encode a minus by the opposite port. For $n$ advances the two responses are $x_n,y_n$. The joint probability row on the twelve by twelve possible readings is

$$
P_n(a,b)=\frac{(1+u_a\cdot x_n)(1+u_b\cdot y_n)}{144}.
$$

With at most $K$ opportunities, form $P$ from rows zero through $K$. When these are independent, $B=(PP^\top)^{-1}P$ satisfies $BP^\top=I$. For each contact take the column of $B$ indexed by the two answers. Their average is unbiased for the actual count fractions conditional on **any** intervening histories under the specified independent challenges. Neither the activation rate as a prior nor the revealed histogram enters this inversion. Individual estimates can be negative. One contact alone cannot give its count exactly.

**How far the inference goes.** The separate probabilities span at most seven coordinates, a constant and three components from each hand. The joint probabilities span the products of the four augmented coordinates on each side. At even counts each augmented hand lies in a fixed subspace of dimension at most three, since projection onto the cycle axis is constant. At odd counts the subspace is turned by $V$. Extend each of the four spaces to dimension three if needed. The even and odd product spaces have dimension nine each, with intersection of dimension at least four from the two intersections of dimension at least two. The total dimension is at most fourteen.

The [exact elimination](wait_reader.py) uses a constant and the first three independent contrast axes per hand. It reaches both bounds. With separate marginals the first dependence uses counts 0 through 7. With both answers on the same contact the first dependence uses 0 through 14. In each case the coefficients sum to zero and their count-weighted sum is nonzero. Splitting the coefficients by sign and normalizing therefore gives **two different means with identical data**. The [test](test_wait.py) verifies both witnesses in all six coordinates. Exact invertibility up to count 13 gives no guarantee of useful precision there.

### Held readings

For four opportunities use 512 whole 20-home releases. For eight use 192 whole 80-home releases. The [receipt](wait.json) gives the seed ranges, native atlas and whole-book digests, then counts indexed by advances and the two terminal signed ports. The reader sums over the advance index before inference. Each level keeps every launch. The table shows the largest three count classes per horizon by count value. The tests keep all fourteen estimates, including the negative ones.

| Opportunities | Advances | Predicted | Inferred | Revealed | Radius |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 2 | .0851 | .0794 | .0870 | .0908 |
| 4 | 3 | .3538 | .3551 | .3520 | .0949 |
| 4 | 4 | .5516 | .5610 | .5527 | .0711 |
| 8 | 6 | .2191 | .2338 | .2193 | .0772 |
| 8 | 7 | .3903 | .3814 | .3938 | .1120 |
| 8 | 8 | .3043 | .3213 | .3020 | .1611 |

All fourteen bands contain both comparisons. Direct activation rates are .8622 and .8618 against .8618. A second control keeps both predicted terminal marginals exactly and makes the hands independent. Score each joint answer by the sign of its probability difference between the shared and independent models.

| Opportunities | Contacts | Shared | Independent | Measured | Radius |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 15,360 | .1264 | .0176 | .1345 | .0308 |
| 8 | 23,040 | .1224 | .0211 | .1167 | .0252 |

The shared forecast passes and the independent forecast fails at both sizes. All radii are rounded up using the [joint 95 percent plan](WAIT_PLAN.md). Directed tickets are disjoint across contacts. The bounds assume ideal independent tickets. Within each contact the hands deliberately share their activation. Reusing the same terminal answers across scores requires no independence between scores.

## 2b · Clock control on one chart

Homes 0 and 1 on the 20-home chart, like every other adjacent pair, can reconstruct the same advances from their separate sent reports and receipts. The [audit](wait_replay.py) checks this agreement, replays the native poles with separate cuts, obtains $L$ by averaging the two conditional forecasts, checks the sharp trials and verifies every direct and copied word. All three service orders agree at the first preparation on each chart.

Now expose the actual count for a separate control. Use only the 20-home chart and port 1. Two and four advances end on completed cycles. Both arms are eligible at the same contacts. Each chooses its question independently.

| Hand | Advances | Trials | Forecast | Measured | Radius |
| --- | ---: | ---: | ---: | ---: | ---: |
| X | 2 | 232 | .1269 | .0259 | .2504 |
| X | 4 | 1,415 | −.6115 | −.6071 | .1014 |
| Y | 2 | 233 | −.5063 | −.4764 | .2499 |
| Y | 4 | 1,407 | .8451 | .8479 | .1017 |

For one common phase and fixed tilts the deficits $1-m$ have a common ratio across these cohorts. The ratio intervals are 1.2296 to 2.3606 for X and .0292 to .2069 for Y. They exclude that model without transferring calibration between sizes or requiring simultaneous survival.

This construction gives calibrated **shared advances on one contact**. Adjacent contacts do not in general advance together. The test does not distinguish an added wait between opportunities, prove a common metric across contacts or establish a frequency in physical units. A controller retaining a word and computing the same response is observationally equivalent. The result gives no particle or rest mass assignment.

In a [relay experiment](DWELL.md) each home runs both hands independently of its partner. A return timed at both ends distinguishes a measured wait from a delay outside the timed interval.

~~~sh
python -B -m model.candidate_laws.janus_balance.alternating.wait_replay
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/alternating/test_wait.py
~~~
