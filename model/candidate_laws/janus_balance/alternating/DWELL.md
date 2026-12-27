# Can an independently ticking relay account for its own delay?

**Yes, when it starts timing on receipt.** When it starts timing only on reflection, the same wait looks like additional travel. After correction the two estimates are 1.97 and 3.94 local opportunities. The sender alone has exactly the same probability law in both groups for its clock answers.

Experimental Janus Balance. Janus is the reference candidate and the final law is unknown. This OPH-09 experiment uses the [two hands](WAIT.md) at each end of a marked contact. The two clocks advance independently. It tests a distribution of local opportunities, without calibrating their physical duration.

[Plan](DWELL_PLAN.md) · [Local service](dwell.py) · [Terminal reader](dwell_reader.py) · [Independent replay](dwell_trial.py) · [Receipts](dwell.json) · [Checks](test_dwell.py)

## 1 · What crosses?

Use all [matched pairs](../odds.py) on the 20 and 80 home charts. A marker uses port 0 on the matched contact. Unmarked words use 3. Both compare that port with itself. For instance, on a contact with lower address A and higher address B, A opens with a marker. Its fair first sign selects one of two origins for the relay clock. B gets the mark, makes one pair of ordinary reference comparisons on its two other gateways and makes a second pair only if the first would advance its clock. B then reflects the mark. The choice of clock origin has no effect on when B replies.

Each home uses its **own** two side reports for an activation. The first hand uses the next gateway in cyclic order after the matched one. The second uses the remaining gateway. They share the activation locally. Neither hand uses the side neighbour's clock. A starts on emission and reads both hands on the return. B reads both on reflection. A positive launch sign starts B on receipt, a negative one only at reflection. Both readings use independent fresh sharp questions. The sender records the same mark that its partner receives. The same holds for the reflection. The matching, mark codes, decision policy and activation apparatus are supplied.

The [service](dwell.py) responds to actual direct copies. Each choice reads only earlier pages. It takes two deliveries and at most two relay opportunities before A makes its final measurement. Both charts have enough pages. All other contacts, ordinary repeats, opening copies and the last receipt run to completion. The [audit](dwell_trial.py) computes the stopping decision directly from the first relay trials. It verifies all reports, both mark matches and the books under all three orders at the first preparation on each chart. The [receipts](dwell.json) include the level, preparation range, native atlas and full-book digests.

## 2a · Eliminating even an adaptive wait

Work in units of one opportunity to issue the pair of references. Let $T$ count the part outside the timed wait and $W$ the part inside. Suppose A gets $T+W$ independent trials of probability $p=(3+1/\sqrt5)/4$. The relay's wait $W$ may be a bounded stopping time for its own trials with the same probability. Require the sender's trials to be independent of that choice and the durations. Take $T$ to be fixed or determined before the timed wait with the relay's subsequent innovations fresh. A delivered step is the same opportunity on the two sides by this particular service rule. Relating physical clocks would require a further comparison.

Let $a,b$ count the advances on A and B. For positive $t$ set

$$
x=1+(t-1)/p,\qquad y=1+(1/t-1)/p.
$$

Conditional on the durations and relay trials, $E[x^a]=t^{T+W}$. If $b_k$ is the running count at the relay, $t^k y^{b_k}$ starts at one and has conditional mean equal to its current value after one more trial. At a bounded stop its expectation conditional on the initial information is still one. This follows by summing the increments multiplied by the indicators of continuing, which are known before the next trial. Hence

$$
E[x^a y^b]=E[t^T].
$$

For bounded counts this identifies the entire probability law of $T$ given exact joint probabilities of $(a,b)$. Distinct polynomials cannot agree on a positive interval. In particular differentiation at one gives

$$
E[T]=E[(a-b)/p],\qquad
E[T^2]=E[((a-b)^2-(1-p)(a+b))/p^2].
$$

It would generally be wrong to replace the relay's advances by a binomial draw conditional on the realized wait. In the receipt arm, a one-opportunity wait guarantees zero advances.

### What is actually read?

Each home identifies its own challenge by the matching mark. Apart from the arm, the reader gets only the four terminal signed ports per pair. For a count function $f$ use $f(0)$ plus the [linear estimate](WAIT.md) of $f-f(0)$ with count limits four and two. Independent terminal tickets make products of these estimates unbiased for products of count functions. The [checks](test_dwell.py) integrate over all terminal outcomes for all fifteen count pairs and every binary decision to continue after the first relay trial within those limits.

In the receipt arm the clocked delay is $W=1+J$ for a Bernoulli first advance $J$, and $T=2$. In the reflection arm $W=0$ and $T=3+J$. The sender gets $3+J$ opportunities either way. The sum of both legs includes any delay outside the relay's measured interval.

## 2b · Held comparison

Across 1,536 complete 20-home and 128 complete 80-home releases, 10,252 pairs recorded a positive first sign and 10,228 a negative one. The [reader](dwell_reader.py) uses the same coefficients on both charts. Here $t=6/5$.

| Reading | On receipt | Forecast | On reflection | Forecast |
| --- | ---: | ---: | ---: | ---: |
| Sender alone | 3.813 ± .210 | 3.862 | 3.934 ± .210 | 3.862 |
| Corrected mean | 1.971 ± .220 | 2 | 3.935 ± .220 | 3.862 |
| Mean of $t^T$ | 1.441 ± .091 | 1.440 | 2.053 ± .091 | 2.026 |
| Mean of $(T-2)^2$ | .395 ± 1.097 | 0 | 3.917 ± 1.098 | 3.585 |

All eight forecasts are in band. The last three intervals are disjoint between arms. The simultaneous 95 percent radii use the [reserved variance bounds](DWELL_PLAN.md), rounded up. Conditional on arm assignment, matched pairs use disjoint indexed tickets. The references held by other homes are copied and do not enter a different pair's activation. The bounds assume ideal independent tickets.

The finite readings allow spread around two, even though the service calculation gives exactly two in the receipt arm. The experiment distinguishes **timed and untimed dwell**. It leaves transit and any other unrecorded processing tied within $T$. It supplies neither a one-way convention nor a conversion to metres or seconds.

~~~sh
python -B -m model.candidate_laws.janus_balance.alternating.dwell_trial
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/alternating/test_dwell.py
~~~
