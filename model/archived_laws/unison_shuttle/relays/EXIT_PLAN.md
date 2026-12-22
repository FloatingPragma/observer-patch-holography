# Does a field reading predict a later exit against the charge gradient?

**1 · Same five settled releases.** This follow-up to the
[Shuttle exits](../exits/README.md) and [first choices](PLAN.md)
uses the five ordinary neutral L3 deliveries at 0, audited
at 1279. Earlier results and the issue of field routing are
known. Use active labels $t=2,\dots,T-1$ after the contacts,
before the guiding close, when the loads already determine
that another write will occur. The origin clock counts
$\pi/(6\log3)$ per active write. Include terminal outcomes
on the following label. No pooling across histories.

**2a · Selection and prediction.** Take a double or vacancy
surrounded through two contacts by single loads. Orient
the three spokes by the charge times the outward sign
(positive at the lower home before multiplying by charge).
In sorted edge order select the first pair with equal
oriented gain $f_t$ and equal oriented total gain $J_t$
since opening. Choose once per home without the closing
observation or later events.

Compare the first minus second oriented values. Use as
primary predictor the average of the incoming opening mean
$Y_t$ and previous closing reading $C_{t-1}$ plus the loop
correction $-Bz_t$ in the [electric balance](../cycles/METHOD.md).
The current contribution cancels on this pair. Also test
the incoming opening alone, the negative loop kick alone,
and the same primary predictor without the loop correction.
Use each on all chosen pairs and separately when the
predictor points **against** the gradient fixed by charge,
$P J_t$ with $P$ orthogonal projection onto incidence
gradients. Require a gradient contrast larger than $10^{-8}$
in magnitude in this last test. Omit exact predictor ties.

Record the direction of a move to one of the pair on the
first contact of that home at $t+1$ with positive priority.
Also record which spoke was first with positive priority
even if the sign stayed. Other outcomes contribute zero.
On even $t$ only check the independent $Y_{t+1}$ contrast at those actual
moves against the predicted direction. At this point the
guiding close and winner have selected the movement.
Condition on even opening means, the appointment and transfer
history, closing errors and loop errors. Odd opening means
then retain their independent errors. This parity split is
fixed before extraction. It prevents one test's target noise
from selecting a later test in the same meter sum.
Use the normalized sum with standard error $\sqrt{6n}$
on $n$ distinct pairs. Report as a check of meter agreement.

**2b · Competing predictions.** On tied spokes, test equal
preference. In the subset where charge alone favours the
other direction, test any preference for that other direction
or equality. Allow the other spoke, contact priority, and
fresh fair exchanges. Assume conditionally independent
fresh steering errors within a write at disjoint stars.
For each outcome multiply $1+\lambda$ on a predicted hit,
$1-\lambda$ on an opposite hit, one on other starts, then
mix equally over $\lambda=2^{-j}$ for $j=1,\dots,10$.
Keep a separate reversed test for equal preference only.
Stop at actual consent. Share 1% across five histories and
four predictors with two outcomes and three directional
tests per outcome, plus two two-sided Gaussian meter checks
per predictor, 160 comparisons in all. The targeted rival
is monotone in the charge gradient at equal currents with
exchangeable fresh errors. A win cannot exclude dependence
on other aspects of the current history. No field term can
further change the law's split if incoming loads, actual
appointment order and winner are fixed.
