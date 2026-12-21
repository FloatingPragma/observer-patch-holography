# Three independent comparisons of question rates

Duet L0 · 22 December 2026 · 2a and 2b · OW-27

**The first two products fell below one. A separate draw with a
different sampler did not reproduce the shortfall.** The experiment
asks whether observers 0, 6 and 15 can recover consistent *relative
contact rates* when the same traveller may disappear. The comparison
does not assign seconds or physical distances.

[Opening and five clocks](README.md) · [First calculation](compare.py) ·
[First readings](compare.json) · [Separate sampler](repeat.py) ·
[Both results](repeat.json)

## Which count predicts exposure?

Start at the marked meeting of the five homes. At 6 count questions
through the next meeting, or record the earlier departure. On the
intervals that finish at the next meeting, let $N=1+Q_6$ include
that last question. Observer $j$ counts $Q_j$ interior questions
and $C_j$ of those shared with 6. The other $X_j=Q_j-C_j$ occur
while 6 is silent. Separately 6 reports whether $j$ participates
in its **first** question after the start. Call that indicator $B_j$.
Measure it on all starts, including every departure.

Write $r_j$ for the proposal probability of touching $j$ and $c$
for the probability of touching both $j$ and 6. These probabilities
are used to prove an identity. They are absent from the estimator.
Conditional on the full sequence of 6's questions through a return,
each of its $N$ questions is preceded by a run of contacts missing
6. Such contacts cannot change the price, score or loss opportunities
at 6 before departure on [these openings](SETTLE.md). The external
hands may turn but keep their upper readiness. The intervening
runs are therefore independent of the survival test at 6.

Thin a run to contacts touching either $j$ or 6. Before one question
at 6 the mean number touching only $j$ is $(r_j-c)/r_6$. The first
question at 6 includes $j$ with probability $c/r_6$. Thus

$$
\frac{E[X_j\mid\text{return}]}{E[N\mid\text{return}]}+E[B_j]
=\frac{r_j}{r_6}.
$$

Use the ratio of the two totals and the separately observed fraction.
No counts at $j$ have to be stopped at a distant cancellation. A
change in which contacts reach 6 can be detected. The [control](forecast.py)
doubles the proposal weight on 6–16 alone. The ratio for each of
the four other homes becomes $165/195$ instead of 1.

## Three disjoint groups

Choose the following partition after seeing the first return totals
and before computing the ratios. Use separate starts for each edge
so the product cannot cancel arithmetically.

1. Read 0/6 on double launches where 6 answers ready at the start.
2. Read 6/15 on double launches where 6 waits at the start.
3. Read 15/0 on vacancies, dividing the two estimates relative to 6
   on the same starts. Keep their covariance.

All three groups have the same proposal rule. Hence the population
product is 1 even if the three marginal rates differ. A common
rescaling of all rates remains invisible.

| Sample and placement | 0/6 | 6/15 | 15/0 | Product | Nominal 95% interval |
| --- | ---: | ---: | ---: | ---: | ---: |
| First, 16 | .99845 | .99127 | .98354 | .97345 | [.94787, .99971] |
| First, 12 | 1.00041 | .98193 | .99362 | .97606 | [.95561, .99695] |
| Repeat, 16 | .99629 | .99990 | .99959 | .99578 | [.97717, 1.01475] |
| Repeat, 12 | .99441 | 1.01336 | 1.00101 | 1.00871 | [.99363, 1.02401] |

For the first row the raw ratios of interior question totals are
1.474, .729 and .895. These include the effect of losing journeys.
The archive gives the raw ratios, counts and errors for every row.

The first sample used 65,536 starts per sign and placement with
Philox. After seeing **both misses**, fix the same three groups,
a unit product and a competing persistent product .975 for one
independent check. Use 131,072 starts per sign and placement with
PCG64DXSM and seed [202612220217, placement index, sign index].
The first sampler rejects offers missing the five observers.
The second uses integer tickets for the original 1,200 units of
proposal weight, keeping only tickets touching 0, 6 or 15.
It draws replies only where they can change the required records.

Pool the two log products within each sample by inverse estimated
variance. The first result is .97505 [.95902, .99134]. The repeat
gives **1.00366 [.99192, 1.01554]**. This interval includes 1
and excludes .975. The original discrepancy remains unexplained.
These intervals concern the products. Some individual ratios miss
1 even on the repeat.

### Separating two sources of fluctuation

Conditional on the observed questions at 6, the sum of $X_0$ is
negative binomial with as many successes as the total $N$, and
success probability $165/250$ in the original lottery. A contact
touching 0 and 15 always touches 6 as well. Thus given $X_0+X_{15}$,
the split is binomial with probability one half. In the first
sample the totals are 134,187 and 132,741, with two-sided
$p=.00516$ for the split. The predicted count at 0 alone is
132,787.5 and the descriptive upper tail is .000928. On the repeat
the split is 263,701 versus 263,429, $p=.709$. These diagnostics
were chosen after the first misses. Neither test establishes a
cause of the shortfall.

For the intervals let $I$ be the return indicator and
$a_j=\sum I X_j/\sum I N$. Each launch contributes
$B_j-\bar B_j + I(X_j-a_jN)/\overline{IN}$ to the linearized
rate error. Divide by the estimated rate for a log error and
subtract the two log errors on the same launch for 15/0.
Sum variances over the disjoint groups. Use normal intervals
on the log scale. No simultaneous coverage is assumed.

Run both comparisons from the repository root.

~~~sh
python -B -m model.candidate_laws.duet.openwave.face_clocks.compare
python -B -m model.candidate_laws.duet.openwave.face_clocks.repeat
~~~
