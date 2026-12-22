# A first law for the next load answer

[Original question](INNOVATION_PLAN.md) · [Reader](innovation.py)
· [All measurements](innovation.json) · [Tests](test_stress.py)

## 1 · What is held fixed?

Choose any legal order. Reveal the past and the incoming loads
a,b at the next contact, before either of its fresh offers.
The order was fixed by earlier reports. The independent continuous
offers have the same centre. Under [Thread](../law.py) the larger
wins the extra unit if the sum is odd. Conditioning on the offers
themselves would make the answer certain. Conditioning on a future
stopping time could also bias the odds.

Let J be the observed gain of the lower address, $m=(b-a)/2$ and
$r=J-m$. The odd case gives $r=\pm1/2$. The even case gives zero,
including when $0,2$ becomes $1,1$ with a nonzero transfer.
The surprise of the actual load answer at the fair rule is

$$
 -\ln P(\text{output}\mid\text{past},a,b)
    = 48\ln2\,Q,\qquad Q=r^2/12 .
$$

In the [action convention](../../unison_loom/ACTION.md#work-and-stability)
let c be the pre-step central reading, g the central loop gradient
and h the step. Midpoint work for gain j is
$W(j)=j(2c+j-hg)/12$. At common c and g the mean of W over the
two fair choices exceeds $W(m)$ by Q. Evaluating this polynomial
at a fractional m is a reference calculation. Every measured
repair uses the original integer rule.

**Opening exception.** The first offers also initialize the
links. On this write the two gradients can differ. The average
of $W(J)-W(m)$ using each choice's own gradient includes
$-h r_+(g_+-g_-)/24$, with $r_+$ the residual when the lower
home wins. [Innovation.lean](Innovation.lean) proves this correction.
On later writes the gradient uses the pre-existing links, so
the fixed-gradient comparison applies. The transfer-first price
$j(2c+j)/12$ works also at initialization. Reporting Q from every
write does not equate it to the actual midpoint excess on write 1.

## 2a · Why the coefficient survives changes of preparation

For a finite list of possible odd comparisons, distinguish visits
and their pre-offer histories. Give each an exposure weight $w_i$
and a lower-win probability $p_i$. Include even comparisons with
zero cost and zero load entropy. For binary entropy h in nats,

$$
 H=\sum_i w_i h(p_i),\qquad
 Q_{\rm fair}=\sum_i w_i/48,\qquad
 48\ln2\, Q_{\rm fair}-H
 =\sum_i w_i D_{\rm KL}(\mathrm{Ber}(p_i)\Vert\mathrm{Ber}(1/2)).
$$

For nonnegative weights, equality holds precisely at fairness on
every exposed choice. [Causal.lean](Causal.lean) checks the bound,
equality and the following derivative for differentiable weights
and probabilities through fairness,

$$
 H'=48\ln2\, Q_{\rm fair}'=
 48\ln2\,\left(\sum_i w_i p_i(1-p_i)/12\right)' .
$$

The last term centres each fluctuation at its own changing mean.
Both slopes vanish at constant total exposure. A nonzero example
is the [three-contact experiment](../seat_joint/BALANCE.md).
There are two odd feeders, then an odd last contact with probability
$1-f$. Thus $Q_{\rm fair}=(3-f)/48$. The first feeder is fair,
the second matches it with probability f, and the last offer
decides a load only for unequal inputs. Their load entropy is
$\ln2+h(f)+(1-f)\ln2$, also the entropy of the six words.
At $f=1/2$ its slope is $-\ln2$. The [full midpoint work](ENERGY.md)
has twice the fluctuation slope there because the conditional
mean gain also contributes. This explains the two prices.

The theorem concerns finitely many conditional questions. No
exchange of a derivative with an unbounded settling time is needed.
A deterministic lower winner on 0,1 has the same squared residual
and no entropy. The fair probability comes from the fresh offer
rule. A measurement of the quadratic cost alone cannot prove it.

## 2b · How receiver 0 checks the cost

Let D be the signed ring traversal matrix with rows indexed by
corner and columns by edge. Let $L_{3,t},L_{2,t}$ denote the
two measured complex loop traces and $m_v$ the number of edges
on the loop. Use

$$
 y_{v,t}=(2\Im L_{3,t}-3\Im L_{2,t})/5,\quad
 \widehat J_t=O_{t+1}-O_t+
   D^\top\mathrm{diag}(6/m_v)y_t/3 .
$$

Here O is the average of the two measured openings. Use the
last closing for the last $O_{t+1}$. The central projection
of the [update](../../unison_loom/connection.py) gives J before
detector error. No decoded links, words or gains enter this
instrument. Independently read J, m and r from the two homes'
paired words. The meter estimate of the cost is
$\sum r(\widehat J-m)/12$. The coefficient reported in
[the table](README.md#2a--the-ordinary-spheres) divides that sum
by $\sum r^2/12$.

For the noise calculation condition on the initial preparation,
offer differences, earlier closing errors and the resulting
comparisons. The ideal Gaussian opening averages are independent
of the differences. The loop errors never set appointments.
The last closing error has no role in deciding to stop. In
$\sum r(\widehat J-m)$ each opening receives coefficient
$r_{t-1}-r_t$ with $r_0=0$ on a one-based clock. The last closing
receives $r_T$. The loop coefficient is
$z_t=\mathrm{diag}(6/m_v)D r_t/3$. The variance is

$$
 3\bigg(\sum_t\|r_{t-1}-r_t\|^2 + \|r_T\|^2
          +\frac{13}{25}\sum_t\|z_t\|^2\bigg).
$$

This counts every common error once, including pentagonal loops.
[An audit](test_stress.py) recovers the actual detector errors only
after scoring. All three coefficients clear the log ratio threshold
against zero and reversed response under this conditional model.
Excluding the opening write as a separate check gives
$1.062\pm0.079$, $0.922\pm0.090$, $0.968\pm0.092$.

The measured moment uses the actual residual as a weight. It tests
whether a different instrument tracks that residual. It does not
estimate entropy from electric readings alone. The [additional
hand answers](../seat_joint/ENTROPY.md), winner directions on even
inputs, and continuous offers remain outside H. A source of
spacetime curvature would need its own calibration and a balance
with an independently measured area.
