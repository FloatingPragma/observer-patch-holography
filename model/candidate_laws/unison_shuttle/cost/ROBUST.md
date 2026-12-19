# Can the price mixture differ between settlements?

**Yes. The mean work gap stays positive on both panels.**
This supporting analysis reuses the [measured costs](result.json)
after the [planned comparison](PLAN.md). It adds no new starts.
The figures concern an external average of the comparisons
available to homes 0 and 319 on each history.

[Calculation](robust.py) · [All limits](robust.json) ·
[Checks](test_robust.py) · [Independent record audit](test_cost.py)

## 2a · One unknown mixture per history

Keep the same groups, label alignment and detector calibration.
On start $i$, let $X_i,Y_i$ be the two measured work differences
per opening pair, extra moves less direct disappearance. A
weight $t_i$ in $[0,1]$ may vary with the conditioned choices,
paths and calibration. Fix it independently of the reserved
meter errors. Use the same weight on both groups throughout
that history.

For any such comparison $Z_i=(1-t_i)X_i+t_iY_i$,
$\min(X_i,Y_i)\le Z_i$. The standard deviation of $Z_i$ is
at most the larger endpoint standard deviation by the triangle
inequality, even for correlated prices. With independent starts
compute

$$
M=\frac1n\sum_i\min(X_i,Y_i),\qquad
S=\frac1n\sqrt{\sum_i\max(\sigma_{Xi},\sigma_{Yi})^2}.
$$

The conditional mean of the mixed comparison has lower limit
$M-5S$. To see that this works for all fixed mixtures at once,
choose the endpoint with smaller **true conditional mean**
on each history. Its average is Gaussian under the
[specified instrument](../cycles/METHOD.md) and dominates $M$
sample by sample. Its mean bounds every fixed mixture from
below. This avoids assigning a Gaussian distribution to the
measured minimum.

| Joint instrument | Starts | M | S | Lower limit | After subtracting the gradient |
|---|---:|---:|---:|---:|---:|
| Quiet | 12 | 0.12738 | 0.01581 | 0.04832 | 0.00333 |
| Repeat | 24 | 0.18866 | 0.01189 | 0.12919 | 0.09266 |

Lower limits round down. The [gradient contribution](../cycles/METHOD.md)
is fixed by the conditioned transfers and is identical for
both prices. Subtraction uses the same confidence event.
Opening estimates alone leave zero possible on both panels.
Loop estimates alone clear zero on Repeat only.

For the six displayed or archived comparisons across two panels
and three instruments the one-sided union bound is below
$1.72\times10^{-6}$ under the stated error model. This is an
exploratory calculation. The bound omits calibration uncertainty
and selection among other analyses.

## 2b · What the bound covers

Assume a common opening energy per pair within each history
and no remaining storage. Then [closed-group accounting](Book.lean)
transfers the full lower limit to the **mean difference
of net inputs per pair**. It does not identify who supplied
the energy. Separate prices for individual groups, transfers
or writes remain outside this comparison.

~~~sh
python -m model.candidate_laws.unison_shuttle.cost.robust
python -m pytest -q model/candidate_laws/unison_shuttle/cost/test_robust.py
~~~
