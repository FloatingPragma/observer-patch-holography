# Test the union on each write before combining evidence

**2a · Correction to the inference strategy.** The [two
powers](POWER_PLAN.md) and [separate limits](BOTH_PLAN.md)
have low resolution. The first can lose all information
when positive slopes are common. The second pays for
localizing a positive pair on every write. We can test
the union of the two nulls directly, allowing the true
null to switch on every write.

Take all 4,388 labels, all corners. Use the full sample
choice from the [sign test](SIGN_PLAN.md) with $w=1$,
$a=0.6$ and $b=0.025$. Call its product within write $t$
$G_t$. For the observed slopes $y$ take

$$
P_t=\exp((\sum_i y_{ti}-1)/\sqrt{642v}-1/2),\qquad
D_t=\min(P_t,G_t,e).
$$

When the true sum is at most one the Gaussian exponential
has expectation at most one. When no slope is below −1/500
the sign product has expectation at most one. Under either
null $D_t$ thus has expectation at most one. When both
conditions fail it is bounded by $e$. With $M$ such writes,
conditional independence gives $E\prod D_t\le e^M$. Deduct
$\log(588/10^{-6})$ from the log product and round up for a
lower limit, with zero as the minimum. Use only this one
comparison. The allowance covers even the 588 earlier choices
with this aggregation rule. Model choice and the aggregation
itself are retrospective. This is no independent replication.

**2b · Implication.** A positive result guarantees at least
that many distinct labels with both a positive and a negative
direction in the central phase potential under this calibration.
The test does not say which labels these are.
