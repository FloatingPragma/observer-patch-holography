# How many hidden histories can fail the return test?

**[PC-001823](https://openrsi.foundation/openrsi-physics/commons/p/PC-001823/) · 2a · finite result.** Alice and Bob can bound the fraction of natural arrivals on which the next return probability differs from a fresh preparation by a specified amount. The bound below is attainable, even allowing arbitrary memory. It requires an independently justified late input and independent controls on the ordinary continuation. With no trusted source of fresh randomness, a hidden record can defeat even perfect agreement of the average transition with the fresh rate.

This sharpens the [two-port proposal](PORTS.md) and applies separately to [W's stopped receipts](LATE.md). The question here is the variation **within** the arriving population. [Qian's contribution 9476](https://github.com/OpenRSI-Foundation/physics-commons/issues/9476) gives the stationarity comparison using its total return mass. [Exact checks](sharp.py)

## The records used

Prepare one label. At two equal lags on the specified observer clocks let X and Y indicate its first and second returns in an uninterrupted classical history. Read X in a randomized stopped arm that matches the continuing population through the midpoint. Keep the continuing trials untouched there. Include every launch under a fixed rule for missing records. The designated readouts must reveal the corresponding labels. Use a separate fresh preparation to calibrate the one-lag return probability q. The same statements can test any fixed reference probability in place of q.

Work within one stratum of ordinary records sealed by the midpoint. Let H contain the whole past through that date, including X, the stratum, previous trials and any hidden memory. The data are

* the stopped frequency $x=P(X=1)$,
* the weights $w_u>0$ of a finite input U already present on ordinary continuations, after the midpoint and before the terminal settings, and
* control constraints on $r_u=P(Y=1\mid U=u)$.

Require $P(U=u\mid H)=w_u$ almost surely. An input used only on calibration trials changes the experiment. Allow arbitrary stochastic evolution after the midpoint. Define
$$
 y_u(H)=P(Y=1\mid H,U=u),\quad E y_u=r_u,\quad
 \rho(H)=P(Y=1\mid H)=\sum_u w_u y_u(H).
$$
The expectation identity uses input independence. Observing the right input histogram does not establish it.

**How to get the rates without scoring Y.** In [the separated readouts](PORTS.md#which-other-settings-predict-the-scored-pair), condition the adjacent-setting error rates on the stratum and U. Use the parity interval there for each endpoint return. This needs the same joint local model conditional on the past, concealed independent terminal choices, timing, and intact readouts. Both stations can receive U before those choices. Alternatively use an implication from ordinary records strictly before the scored result, as at W below. Setting aside the score prevents fitting the tolerance to it.

**Scope of sharpness.** Assume only x, w and the specified return rates, or independently attainable intervals for them. With path controls this includes the full measured pair tables when each single sign is fair in each cell. For any feasible endpoint rate take its local table law. After sampling H, U and the endpoint bit with probability $y_u(H)$, draw a whole table from that law conditional on U and the bit. Only positive-probability cases matter. This reproduces every control pair before the independent choice of settings. Stopped observations can be drawn conditionally on X within the stratum. Biased tables, further correlations with the past or additional dynamical restrictions may narrow the feasible set. Bounds on the larger set remain conservative.

## Exact bounds for any group

For any group B of histories among arrivals, determined by H and of mass $s\le x$, put
$$
 L(s)=\sum_u w_u(s+r_u-1)_+,\qquad
 R(s)=\sum_u w_u\min(s,r_u).
$$
Then
$$
 L(s)\le E[\mathbf1_B\rho]\le R(s).
$$
Conditional on u, the two events have masses s and $r_u$. Their intersection cannot exceed either mass or leave more than unit mass in their union. For equality, retain a uniform variable V by the midpoint and make $Y=1$ on $V>1-r_u$ given u. Choose B at the bottom or top of V and fill out X anywhere else. Hidden refinements of arbitrary size are permitted. Only finitely many cuts are needed.

In particular the stratum's two-return mass has sharp interval $[L(x),R(x)]$. Mixtures give intermediate values. Combine strata with their launch weights to obtain the overall interval $[J_L,J_U]$ for $J=P(X=Y=1)$ and the overall first-return probability $p=E X$. The minimum sufficient nonnegative allowance for the worst deficit is $[p^2-J_L]_+$. Every compatible model has $P(Y=1)\ge J$. Divide mass bounds for arrivals by p only when $p>0$.

For groups of mass at least $s>0$, the mean transition is between $L(s)/s$ and $R(s)/s$. These ratios increase and decrease respectively in the weak sense. For $x>0$, taking $s\downarrow0$ gives the sharp almost-sure limits on arrivals
$$
 \sum_{r_u=1}w_u\ \le\ \rho\ \le\ \sum_{r_u>0}w_u.
$$
Indeed any positive-mass violation would violate a group bound. The uniform construction attains each extreme on a small group. **If every column permits a simultaneous interior rate, the data allow rare histories with transition zero and others with transition one.** High precision can still control their total mass.

## Exact absolute error and tail

The largest possible $E[X(q-\rho)_+]$ is $\max_{0\le s\le x}(qs-L(s))$. Select the histories with positive deficit for the upper bound and use the bottom s construction for attainment. The opposite direction gives $\max_{0\le s\le x}(R(s)-qs)$. Both optimizations include zero.

For absolute error the two groups must fit together. The sharp maximum is
$$
 \boxed{\max E[X|\rho-q|]
   =\max_{0\le s\le x}\{q(2s-x)+R(x-s)-L(s)\}.}
$$
Split X into a low group of mass s with $\rho\le q$ and a high group of mass $x-s$. Bound their signed errors separately. Conversely put X on the bottom s and top $x-s$ of V. The signed difference then equals the expression in braces. Absolute error is at least this signed difference for any split, giving equality at a maximizer. Test 0, x and all interior hinges $1-r_u,x-r_u$.

**Tail theorem.** Fix $\epsilon>0$. Let
$$
 a=\max\{s\in[0,x]:L(s)\le(q-\epsilon)s\},\quad
 b=\max\{t\in[0,x]:R(t)\ge(q+\epsilon)t\}.
$$
Then
$$
 \boxed{\max P(X=1,\ |\rho-q|\ge\epsilon)=\min(x,a+b).}
$$
Each feasible mass set starts at zero and is an interval by the ratio inequalities. A threshold outside the probability range gives zero on that side. The two actual tail groups obey the corresponding bounds and are disjoint.

For attainment take $s=a$, $t=\min(b,x-s)$ and put disjoint groups of those sizes in X. Given u put successes of masses $(s+r_u-1)_+$ and $\min(t,r_u)$ on the two groups. These are exactly the intersections of the upper $r_u$ portion of a unit interval with its bottom s and top t. The remainder fits in $1-s-t$. **Use a constant response probability within each group**, the assigned mass divided by its size. Skip empty groups. Assign the residual rate uniformly on the complement, including any remaining arrivals. The two groups now meet their thresholds on every history. This construction allows genuinely stochastic responses after H. A rule requiring every response deterministic given H and U may have smaller tails. Sum separate stratum bounds using the actual stratum weights.

### Interval data

For a box $l_u\le r_u\le h_u$, use l in L and h in R **throughout**, including the absolute and tail maxima. Check the absolute formula at 0, x and interior $1-l_u,x-h_u$.

To see why the two extremes can be used together, take any two group sizes with $s+t\le x$. Since $t\le1-s$, choose the common rate $r_u$ by clamping t to $[l_u,h_u]$. When the interval meets $[t,1-s]$, the low group has zero successes and the high group succeeds throughout. If the interval lies below t, take its upper end, still giving zero low successes. If it lies above $1-s$, take its lower end, still filling the high group. In every case this single choice simultaneously realizes $L_l(s)$ and $R_h(t)$. Use $t=x-s$ for absolute error or the maximizing tail sizes for the tail.

For additional **linear** constraints coupling the rates across columns, the tail still reduces to a finite linear program. Maximize $s+t$ over $s,t\ge0$, $s+t\le x$, the allowed rates and success masses
$$
 0\le d_u\le s,\quad 0\le e_u\le t,\quad
 0\le r_u-d_u-e_u\le1-s-t,\qquad
 \sum w_ud_u\le(q-\epsilon)s,\quad
 \sum w_ue_u\ge(q+\epsilon)t.
$$
This finite linear program is exact by the same constant-response construction. These are population statements. For finite samples carry a simultaneous confidence region for all controls and nuisance rates through the optimization, including the stop and timing allowances. An outer box may be conservative. See [randomized arm estimates](PORTS.md#precision-and-failure-modes).

## What survives imperfect freshness?

Retain the observed w and $r_u$. Suppose the total variation distance of the conditional input law given H from w is bounded by $\delta$ almost surely, or bounded by $\delta$ **in mean**. Either is an extra physical constraint. Use $\tau=\delta\min(s,1-s)$ in the first case and $\tau=\delta/2$ in the second. With $\bar r=\sum w_u r_u$, the sharp bounds for **one** group become
$$
 L_\delta(s)=\max(0,s+\bar r-1,L(s)-\tau),\qquad
 R_\delta(s)=\min(s,\bar r,R(s)+\tau).
$$

**Proof.** Let $m_u=P(B,U=u)$. Half the sum of absolute deviations of m from $sw$ is bounded by $s\delta$ and $(1-s)\delta$ in the uniform case by averaging over each side. In the mean case the two sides contribute at least twice that half-sum together. Conversely any $0\le m\le w$ of mass s satisfying this budget can use constant input laws on the two sides, splitting the complement to complete X. Treat empty sides by omission.

The failure capacities are $f_u=w_u(1-r_u)$. The smallest attainable success mass on B at fixed m is $\sum(m_u-f_u)_+$. Starting at $sw$, the excess above these capacities is $L(s)$ and the vacant capacity is $L(s)+1-s-\bar r$. Transfer mass from excess to vacancy until one runs out or the budget is spent. Each unit moved saves one success and no transfer can save more. This proves the lower endpoint. Apply it to failures for the upper endpoint. This argument optimizes one group at a time. The two-group formulas above assume exact independence.

## Two comparisons

**Three readable edges.** On the calibrated clocks of [the proposed two-port experiment](PORTS.md#which-trials-count), take a single stratum with $x=q=P(U=1)=3/4$. In both input cells use three edges with desired product $2U-1$ on each edge. All single signs are fair. Only the first edge errs, with probability $3/5$ for input zero and $1/5$ for input one. A fair initial sign followed by the specified products realizes every pair. Thus $r_0=3/5$, $r_1=4/5$ without using the scored pair.

| Whole launch population | Earlier directed and absolute bounds in [PORTS](PORTS.md#controlling-variation-over-hidden-histories) | Sharp result |
|---|---:|---:|
| Lower bound on J | 33/80 | 1/2 |
| Upper bound on $E[X\lvert\rho-q\rvert]$ | 3/10 | 23/80 |
| Upper bound on mass with $X=1$ and $\lvert\rho-q\rvert\ge1/2$ | 3/5 | 3/10 |

The earlier bounds use the stated input labels and divide the absolute bound by the tail threshold. Here $J_U=57/80$. The worst absolute error takes $s=1/5$. The tail can only be low. In a group of mass $3/10$, use zero successes for input zero and a conditional success rate of $1/3$ for input one. Its transition is exactly $1/4$. This is a feasible design example. No laboratory counts are claimed.

**W on the reference rule.** [The stopped payments](LATE.md#the-preparation-and-two-choices) imply the label at W's receipt 89 from records through the intake at 88. The launch and first test are receipts 1 and 45. Keep the priority and donor 1 setting fixed. Weight the grants after receipts 39 and 40 equally. Then $x=1/2$. Take U to be donor 0's choice after its 300th issue. The implication gives $r_0=0,r_1=1$. Under a genuinely fresh fair U the transition is exactly $1/2$ almost surely and $J=1/4$. Use $q=1/2$ as a reference here. A fresh-preparation comparison and equal elapsed physical durations would need their own calibrations.

With either input allowance $\delta=1/100$ and only these marginals, J lies in $[49/200,51/200]$. Uniform control keeps every conditional transition within $1/100$ of half up to null events. The mean allowance admits two groups within arrivals, each of mass $1/100$ of all launches ($1/50$ of arrivals), one with certain input zero and one with certain input one, with a fair input elsewhere. Even the joint frequencies of X and U match fresh operation. These weights and allowances are hypothetical, separate from the executable receipt proof.

## Without a trusted late input

Fix p and J in a single population. Every model satisfies
$$
 |pq-J|\le E[X|\rho-q|]\le q(p-J)+(1-q)J.
$$
The first inequality is averaging, the second is the chord bound for the absolute value on $[0,1]$. With only these two constraints and $p>0$ the lower endpoint uses the constant rate $J/p$ among arrivals. Additional sealed records can raise that minimum. For $p=0$ both bounds vanish.

The **maximum** is attainable whenever an unobserved advance draw of the ordinary continuation is allowed. Draw the response table and ordinary future inputs by the midpoint from their original joint law conditional on the past. Keep them sealed, still choosing the experimental arm and terminal settings independently. Reveal only the usual outputs on schedule. This preserves even the observed control distributions and the held-out score, with $\rho$ now zero or one. At W a stored fair donor bit independent of X gives $J=1/4$ and absolute error $1/4$ at the half reference, against zero for a genuinely fresh bit. With J free over an interval maximize the affine upper bound at an endpoint.

Thus perfect measurement of the ordinary joint mass can suffice for the stated one-sided test. It cannot by itself exclude advance information in the hidden past. These conclusions concern the specified label and lag. No full Markov law or particular cause of a failed stationarity test follows.

Run **python3 -IBS sharp.py** for exact rational examples, four-history enumeration, rate boxes and checks of the tail witnesses.
