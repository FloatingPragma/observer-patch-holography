# Does the measured turn select a unique repair?

**2a · Janus Turn, positive hand.** Freeze this test after the [routing comparison](PLAN.md) and before two independent sets of releases. The final law remains open. Use the same screens, delivery, kernel and contact grouping. Use seeds 44170000 through 44174095 on 20 homes and 44180000 through 44180511 on 80 homes. Check every receipt against its sender, every opening against the arrival rule and both endpoint releases against all three Python orders.

Read the signed incoming direction $p$ and the two fresh signed directions $a,b$ from the author's word and the incoming messages in its journal. Classify them only by

$$
\sigma=\operatorname{sign}[(p\cdot a)(a\cdot b)(b\cdot p)].
$$

Count repeated axes separately. They do not contribute to this detector. For each class of three distinct axes record the mean sign of $b\cdot(a\times p)$. Every comparison counts once. Keep the four intervals on both screens regardless of outcome.

## Two hypotheses

Fix the three pair margins of the [signed table](ENTROPY.md), the next requests and the mean vote. Let $t_\sigma$ be the expected signed orientation in class $\sigma$. Each class has probability $5/18$ at every input. Hence the vote fixes their sum. Test the following distinct predictions.

* **Affine preparation mixtures.** Set $d=(\sqrt5-1)/4$. The flag calculation predicts $t_\sigma=d^2\sin(72^\circ)\sqrt{2/5+2\sigma/(5\sqrt5)}$. The two means are about 0.04271 and 0.06910 for negative and positive class respectively.
* **Entropy maximized with one total vote.** Keep the same pair margins. Write $c=1/\sqrt5$, $k_\sigma=c^2+d^3(\sigma c-c^2)$ and define

$$
L_\sigma(t)=\frac14\sum_{y\in(1-2c+k_\sigma,\,1-k_\sigma,\,1-k_\sigma,\,1+2c+k_\sigma)}
\operatorname{atanh}(t/y).
$$

This model predicts $L_+(t_+)=L_-(t_-)$, even if the total vote must be estimated. At the specified total, the two predicted means are about 0.05491 and 0.05690.

The alternatives preserve the conditional distribution of the vote and second signed direction together at fixed input, hence the [masked](reader.py) comparison of first replies at an isolated later entry cannot decide between them. The test here matches the earlier and later readings.

At each observed class count $n>0$ use the half-width $\sqrt{2\log(160)/n}$. The class and orientation pair has the same distribution for every entering port by rotational symmetry. Independent fresh choices therefore give independent draws even though the entering ports interact. Condition on the list of classes for this statistic. Use a union bound for 95 percent simultaneous coverage. Fail on a missing class. Compare the intervals to both predictions and test whether the two ranges of the increasing functions $L_\sigma$ overlap within each screen. No angular frequency, particle or geometry is inferred.
