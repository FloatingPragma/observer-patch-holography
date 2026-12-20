# Which reading needs a second source?

[Matched plan](PLAN.md) · [Eight replays](matched.json) ·
[Crossed plan](CROSS_PLAN.md) · [Crossed response](cross.json)
· [Flow plan](FLOW_PLAN.md) · [Local balance](flow.json)

## 1 · A common transfer with two measured costs

Use the [eight original outcomes](../seat_joint/README.md) for
the comparison at 105–107 on active write 3. At both homes it
is the last contact of that write. Read the four reported loads
in order $(a,b,x,y)$ at 105, incoming then outgoing. Average
uniformly inside each of the following three sets.

| Group | Word at 105 | Meaning |
|---|---|---|
| A | 0 or 40, each twice | Equal incoming loads |
| B | 10 or 30 | Unequal and stay |
| C | 12 or 28 | Unequal and exchange |

Changing from one set to another leaves every home's end-load
distribution unchanged. The two feeder edges also retain their
individual distributions. Only the three gains on edges 168,308,310
can change. On 310, J is zero in A and B and equiprobable ±1 in C.
Even an arbitrary joint price of the incoming pair and another of
the outgoing pair cancel between B and C. This allows interactions
inside the pair. A joint price of the whole transition is a
different hypothesis.

The closing reading on write 3 or average opening on 4 equals
a common offset plus J at each edge. For these balanced
contrasts the term linear in the offset cancels in the square.
Only the central component of the electric field changes, so the
difference of the sum of squared readings divided by 12 equals
the kinetic difference. Use the real loop traces on 4 for the
potential $V=\sum_v (6/m_v)(1-\Re\operatorname{tr} U_v/5)$.
Here $m_v$ counts edges and the two traces add. Common errors
cancel across masks. All quantities use [the calibrated
action](../../unison_loom/ACTION.md). The assignments of costs
and the magnitude of the step are supplied.

| Whole-sphere contrast | Kinetic, both meters | Loop potential | Sum | Corrected energy | Midpoint work | Integration error |
|---|---:|---:|---:|---:|---:|---:|
| B minus A | 0 | 0.004831 | 0.004831 | 0.003408 | 0 | 0.003408 |
| C minus B | 0.083333 | 0.017261 | 0.100594 | 0.095844 | 0.083333 | 0.012510 |

The gain signs and potential shifts come from the measured reports.
The correction and the integration error use the field decoder.
[Balance.lean](Balance.lean) shows why changing the relative
normalization of the two uncorrected costs cannot pay both
differences with additive home stocks. Write v,w for the two
potential contrasts. In units of the tested electric coefficient,
the residuals are $kv,1/12+kw$. Their maximum absolute value
is at least $|v|/(12(|v|+|w|))=0.01822$ for any k. With a
nonnegative k, even a pair price of the above kind leaves the
second contrast at least $1/12$. The result assumes no additional
supply, work, storage or flux difference.

## 2a · A signal neither local history predicts alone

On the same opening change the magnitude of the offer difference
on 408, joining 73 and 75, on write 1. The nearest of the four
contact homes is eight home steps away. The loop update connects
97 to 100, 155 and then 151. This counts update dependencies.
It gives no physical length. At fixed mask, the four contact
homes have identical direct reports through 3 and the same
previous versions from neighbours. After changing the initial
difference by +25%, appointments change elsewhere. Exclude this
panel under the [matching rule](CROSS_PLAN.md). All five others
match globally on words, winners, order, gains and signs through 3.

Only loop 151 among the four affected by the mask now has a
background shift on 4. There only the last edge 310 contributes
a changed gain. The central generator commutes with both blocks.
If the complex change in a block trace at J=0 is z, the change
for another J is $z\exp(i\alpha J)$ with
$\alpha=1/9,-1/6$ respectively. Use mask 0 to calibrate z, then
predict the other seven shifts. The [reader](cross.py) finds
maximum error below $10^{-14}$. A zero interaction or opposite
rotation misses the −25% case by at least $5.6\times10^{-6}$.
An [independent calculation](test_cross.py) also predicts the
even real cost from the odd imaginary response. All these
precisions depend on the paired preparations.

For −25% versus unchanged and mask 1 versus 3, the difference
of differences in measured potential is $-6.308\times10^{-7}$.
Only 151 contributes. The [commitment audit](test_cross.py)
checks that at version 3 the mask changes records at 104,105,107
only. The other control changes 62 homes, the nearest 109 and
111 at two steps. No single home or neighbouring pair sees
both changes by this cut, including imported prefixes.

[Cross.lean](Cross.lean) shows that adding separate functions of
the two choices cannot change their mixed contrast. In particular,
even a sum of individual home and adjacent-pair prices of those
histories leaves an absolute residual of at least
$1.577\times10^{-7}$ in one cell, less the uncertainty per cell.
A loop price can see both. This bound concerns the uncorrected
account and these preparations. The interaction also shifts
the derivative of the mean uncorrected cost with respect to the
equal fraction f by $3.018\times10^{-8}$, while the [word entropy
derivative](ENTROPY.md) stays unchanged. A common proportionality
with only background-independent derivative corrections fails.

## 2b · Where the mixed term goes

For each edge use the normalized inner product
$\langle X,Y\rangle=\Re\operatorname{tr}(X^\dagger Y)/5$.
Write E for electric momentum, B for the gradient of V, h=1/3,
and $JY$ for the central kick. Primes mean after the write.
Split the gradient among incident loops a. Then

$$
 k_e=\langle E,E\rangle/2,\quad q_e=-h\langle E,B\rangle/2,\quad
 F_{ae}=h\langle E',B_a+B'_a\rangle/2,\quad
 W_e=\langle(E+E')/2,JY\rangle .
$$

[Flow.lean](Flow.lean) checks the edge and regional identities

$$
 \Delta(k_e+q_e)=W_e-\sum_a F_{ae},\qquad
 \Delta V_a=\sum_e F_{ae}+R_a .
$$

The second equation is the hypothesis on the measured loop
change. Summing over a region cancels internal transfers and
leaves signed boundary terms, source work and R. The field
step uses an endpoint approximation to the change in loop
potential. [The reader](flow.py) computes its error R by
differentiating each factor of the loop along the action drift
and integrating at interior Gauss nodes. Only the measured first
turns and gains through 3 enter this prediction. Orders 8 and
12 agree within $10^{-12}$. No intermediate observer tick is
added. The loop changes measured on 4 check the prediction.

On the same crossed comparison the model correction adds
$9.018\times10^{-7}$. The remaining $2.710\times10^{-7}$
agrees with the independently predicted integration error
at 151. The mixed work is zero within $10^{-12}$. Thus the
effect requires a joint field term. It provides no evidence
for a new material force. The integration error is real for
this discrete recipe and cannot be silently dropped from
a claim of exact conservation.

The work itself has a separate meter estimate. Multiply J by
the sum of opening average and closing at 3, divided by 12.
Substituting the next opening for the closing gives the same
balanced contrasts within $10^{-12}$ on every eligible panel.
The source must still explain the positive work in C minus B.
The [fluctuation measurement](ENTROPY.md) identifies one part
of it. It supplies no opposite payment or stress tensor.
