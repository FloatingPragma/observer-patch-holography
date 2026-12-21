# What can a silent observer predict?

Duet L0 · 22 December 2026 · 2a and 2b

**At launch, 0 can predict a 5.098% chance that its very next
question returns the sign.** On those returns, 6 has already ticked
at least once before the refund in 814 of 6,613 cases. From 0's
launch record, even knowing the next question will be a refund,
the best guess of the number of intervening ticks at 6 has a
12.09% chance of being wrong. Both observers can check the actual
count once they compare journals.

[Forecast and replay](silence.py) · [Counts](silence.json) ·
[Longer returns](BRACKET.md) · [Opening](README.md).
From the repository root run

~~~sh
python -B -m model.candidate_laws.duet.openwave.second_visit.silence
python -B -m pytest -q model/candidate_laws/duet -k second_visit_silent
~~~

## Two forecasts from one launch

Use the same 65,536 conditional launches of each sign as the
[first draw](SAMPLE.md). Start immediately after 0 sends the sign
to 6. On a refund, count each home's own questions and ready marks
**strictly between** the two contacts. Silence at a home means
zero intervening questions there. Another home can receive a
question and give a ready answer during that silence. The clocks
need no ordering of unrelated events.

| Outcome per launch | Predicted probability | Observed count |
| --- | ---: | ---: |
| Both silent, then refund | .042267 | 5,455 |
| Only 0 silent, 6 waits throughout | .002551 | 344 |
| Only 0 silent, 6 ticks at least once | .006162 | 814 |
| Only 6 silent, 0 waits throughout | .000342 | 42 |
| Only 6 silent, 0 ticks at least once | .021432 | 2,797 |
| Refund with neither silent | .127247 | 16,477 |
| Cancellation before refund | .800000 | 105,143 |

Add the first three cells for the forecast at 0. At 6 add rows
one, four and five, predicting 6.404% against 8,294/131,072.
The seven predictions lie inside the simultaneous 99% exact
binomial intervals with Bonferroni correction. This reuses a
draw whose totals were already examined. We specified the split
before extracting it and recovered the earlier histograms and
[clock totals](bracket.json) exactly. The separate [shortfall in
tag pairs](FULL.md) remains unexplained.

### Derivation from the first visit

Ignore proposals touching neither 0 nor 6. Other partners stay
upper at price 3 until exit. Their ready probability is
$d=.976409827\ldots$. Of 250 offer units, 85 touch each home alone
and 80 touch both. The [first wait readings](visit.json) give the
two rates $p_i$ at 6 and the mean $\bar p$ on its first question.
Solve $\sum a_i=1$ and $\sum a_i p_i=\bar p$ for the two weights.
A refund before any other question at 0 or 6 contributes
$t_i=a_i p_i\,13d/250$.

If one home is silent there can be no approved hold on 0–6.
In the active home the intervening answer filters are diagonal.
The refund probability sums the squared amplitudes, so a word of
intervening waits and surviving ready marks has weight $t_i$ times
the product of the corresponding entries in this table, summed over $i$.

| Active home | Wait $w_i$ | Surviving ready $r_i$ |
| --- | ---: | ---: |
| 6 | $85(1-p_i)/250$ | $(85-52d)p_i/250$ |
| 0 | $85(1-d)/250$ | $85d/250$ |

At 6 four settings of weight 13 cancel the sign when the peer
approves. At 0 the corresponding moves are unfunded. Neither table
entry includes the final refund. For $K$ intervening ready marks,
summing over all waits gives

$$
P(K=k,\ \text{silent return})
=\sum_i\frac{t_i}{1-w_i}\left(\frac{r_i}{1-w_i}\right)^k .
$$

The total is $\sum_i t_i/(1-w_i-r_i)$. Every term decreases with
$k$, so guessing zero minimizes the probability of a wrong count.
Conditional on a silent return the minimum error is .120864 for 0
predicting 6 and .334664 for 6 predicting 0. This bound uses only
the specified launch and the fact of a silent return. It excludes
the returning journal, any partner version or other observations
revealing what happened. The [five possible exits](BRACKET.md)
give probability .2 of any refund and fix the last two cells.

## Recovering the contact probabilities without assuming equality

Look at refunds with exactly one intervening question in the union
of the two records. Call the probabilities $W_j,R_j$ according
as the question was at $j$ and got a wait or a ready answer.
Let $J$ be the probability of a refund with both silent. Measure
$s$, the survival fraction on a ready question exclusive to 6,
on the first question at 6 in the **double** preparation. Exclude
questions involving 0, keep all future endings including losses.

In the vacancy preparation let $u_6,u_0$ be the probabilities
that a proposal touching either home touches only the named one.
Keep the composition of each class fixed while allowing their
relative frequencies to vary. Then

$$
u_6=\frac{W_6+R_6/s}{J},\qquad
u_0=\frac{W_0+R_0}{J},\qquad
u_{\rm shared}=1-u_0-u_6 .
$$

Indeed, each term $t_i$ receives a preceding weight
$u_6(1-p_i)$ or $u_6 s p_i$. Correcting the surviving ready term
and adding removes $p_i$ for every component separately. The same
sum at 0 requires no correction. Here $s$ transfers across signs
because the same four settings cause loss and all four peers
have the same upper rate. The setting mix and peer admission
must remain independent of the incoming component given readiness.
A changed apparatus would need a fresh survival measurement.

* On double launches 11,279 of 28,198 eligible questions survive.
* On vacancies $J$ has 2,713 events. The four counts in order
  $W_6,R_6,W_0,R_0$ are 166, 318, 19 and 909.
* These readings give $(u_6,u_0,u_{\rm shared})$ estimates
  $(.3542,.3421,.3037)$ against $(.34,.34,.32)$.
  The raw ratio .5216 becomes **1.0356** with approximate 95%
  interval **[.9230, 1.1618]**. We chose this calibration after
  examining the two arms. Its input uses a separate sign from the
  estimated ratio. The comparison is exploratory.

Two additional readings follow. $R_0/(R_0+W_0)=.9795$ estimates
$d$. At 6, $R_6/(R_6+sW_6)=.8273$ estimates
$\sum_i a_i p_i^2/\bar p$. Selection on refund weights the more
responsive component more heavily. Using the calculated
$s=1-52d/85$ and pooling both signs instead gives a corrected
question ratio 1.0441 with interval [.9632, 1.1318].

For counts $w,r,u,v$ in the above order, set $F=1/\hat s$.
The approximate variance of the log ratio is
$(w+F^2r)/(w+Fr)^2+1/(u+v)$ from the multinomial counts,
plus $(Fr/(w+Fr))^2(1/11279-1/28198)$ when using the independent
survival measurement. The intervals include counting uncertainty
under independent launches, with fixed apparatus and proposal rule.

**Could this correction conceal a genuine difference?** The
[control](../../test_duet_limits.py) sums the native readiness
branches for every exclusive proposal and follows each surviving
branch through refund. Doubling only the weight of 6-exclusive
proposals makes the raw ratio about 1.005. The reconstruction
recovers **2**. With the original weights it recovers **1**.

This comparison identifies contact frequencies relative to the
questions that reach at least one of these two observers. It
leaves all interactions reaching neither uncounted. A common
rescaling of their joint activity, elapsed proper time and a
response to a distant source require independent measurements.
The unequal raw count alone supplies no gravitational redshift.
