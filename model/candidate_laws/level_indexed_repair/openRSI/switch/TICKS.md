# Can signal-dependent waiting explain the three reports?

**2a and 2b · two bounded Level 202 placements.** N (33358336) dates the readings by receipts. W (32670721), P (33363969) and Z (33358343) can recover the same three answers using [their own books](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/circulation/sign/three_answers/README.md). The paired command census excludes a stationary reversible Markov explanation **at the level of individual receipts**, even with hidden information. No elapsed duration is assigned to any receipt.

This includes a family with arbitrarily strong dependence of waiting on the current signal. It also quantifies how far a stationary Markov model must depart from detailed balance. Reversibility here concerns probabilities for transitions under exchange of their endpoints. All observer records remain append-only.

## What is measured

Use the [paired tour](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/half_step/README.md), each matched cut fourteen new receipts apart at N. Record $D=+1$ for squared circulation 9, $-1$ for 10 and zero otherwise. Put $S=|D|$. In [N's calibrated pair](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/circulation/README.md) the two marked cases are $(0,0)$ and $(1,0)$. Each is present at 2,304 of the 20,736 starts. For each column sum the product of the statistic at the start and at the indicated later cut, using the same two-step windows throughout.

| Statistic | Start | 14 receipts | 28 receipts |
|---|---:|---:|---:|
| S | 4,608 | 1,632 | 1,194 |
| D | 4,608 | 1,440 | **486** |

The 14-receipt column also agrees on the second gap of each window after summing. The [replay](ticks.py) reads N's [uninterrupted books](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/half_step/books.json.gz) on both placements. The [independent control](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/later.json.gz) gives 512, 160, 126 and 512, 96, 34 on 2,304 starts and passes the inequalities below. The commands and starting census are supplied. The checks compare exact probabilities on these weighted preparations. They give no sampling significance for a noisy laboratory run.

## Leave the 28-receipt contrast out

Suppose each receipt advances a stationary hidden Markov chain with transition $P$ obeying detailed balance, with the same three-valued readout at every sampled cut. Incorporate the detector in that description if needed. Assume the sampled starts have its stationary law. Transition probabilities between cuts must be powers of this same kernel. A controller with a preferred command phase need not meet this hypothesis.

The programmed census balances each of the nine observed starts against all ordered pairs of tickets. That does not prove stationarity of hidden variables at an arbitrary receipt. In particular the commissioned cuts and the steps of the correction program have distinct roles. It is the proposed explanation that must justify the equilibrium and common readout hypotheses.

The operator on square-integrable functions of the hidden data is a self-adjoint contraction. It can have negative eigenvalues. Set $X=P^{14}$. Its spectrum lies in $[0,1]$, and
$$
 P^6=X^{3/7},\qquad P^8=X^{4/7}.
$$
For $f=S,D$ use the spectral measure of $X$ in $f$, multiplied by the number of windows. Its mass is $n=4608$, its first moment $m_f$ and second moment $b_f$ are exactly the two lag columns. For $t=3/7$ or $4/7$ the unobserved moment $\int x^t$ must be at least as large for S as for D, since the corresponding transition has nonnegative probabilities and $S=|D|$. This uses no observed intermediate value, nor does it assume a positive spectrum for one receipt.

For any $0<t<1$ put
$$
 a=\frac{m_S-b_S}{n-m_S},\qquad h=\frac{m_S-na}{1-a},\qquad U_t=h+(n-h)a^t .
$$
The quadratic through $x^t$ at 1 and tangent at $a$ bounds $x^t$ above on $[0,1]$. The interpolation error has the sign of $(x-a)^2(x-1)$ since the third derivative is positive on the interior. Extend to zero by continuity. Evaluating the quadratic on masses $h,n-h$ at $1,a$ gives the upper bound $U_t$ because all three moments agree. For D, apply Jensen to the convex function $x^{t-1}$ under the probability measure weighted by $x/m_D$. It gives the lower bound $m_D(b_D/m_D)^{t-1}$. Hence
$$
 b_D\ \ge\ m_D(m_D/U_t)^{1/(1-t)} .
$$

Using the sixth receipt forces **$494.09<b_{\min}<494.10$** for this lower bound. Even the eighth requires more than 489.86. Both contradict 486. This improves the [equal-interval check](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/circulation/sign/three_answers/README.md) in a particular respect. An ordinary discrete kernel per receipt suffices for the exclusion. The actual discrete process per **command** need not have any such fourteen-step root.

## Which dependence on waiting is covered?

Let an underlying stationary reversible chain have kernel $K$ and equilibrium $\pi$. At each visit to hidden value $i$ register a receipt with probability $p(i)$, using a fresh coin. This may depend on the reported sign and any hidden variables. Assume positive mean acceptance and almost sure subsequent acceptance starting from an accepted visit. Between acceptances the chain can move many times. Durations of those moves play no role.

The chain at receipts is reversible in the accepted law proportional to $p\,d\pi$. For an accepted path from $i_0$ to $i_k$ with no intervening acceptance, multiply the equilibrium path measure by
$$
 p(i_0)\,p(i_k)\prod_{j=1}^{k-1}(1-p(i_j)).
$$
This factor is unchanged on reversing the path. Sum over all possible lengths and intermediate values, then normalize. The Markov property at each acceptance supplies the same kernel for successive receipts. The result includes deterministic sampling on a subset and has no lower bound on positive acceptance probabilities. A proposed model in this class still owes the measured stationary starting law at the registered cuts.

The proof does not cover a directional trigger, a timer chosen after a report and held through subsequent changes, a command controller or a detector depending on past history outside the proposed reversible dynamics. A report which is itself odd under physical time reversal requires a separate test. Reversing a hidden velocity on path reversal is a different symmetry from ordinary detailed balance used here.

## How far from detailed balance?

Keep stationarity and the time-independent receipt kernel but allow irreversibility. Then
$$
 \|(P-P^*)/2\|_{L^2(\pi_{\rm receipt})\to L^2(\pi_{\rm receipt})}>1/600 .
$$
Here $\pi_{\rm receipt}$ is the stationary law of this proposed kernel. This is a necessary bound for the exact counts and the stated Markov representation.

Write $Q=(P+P^*)/2$, $A=(P-P^*)/2$ and $\delta=\|A\|$. The Markov kernel Q is reversible. By telescoping powers twice,
$$
 \left|\langle f,(P^m-Q^m) f\rangle\right|
 \le {m\choose2}\delta^2\|f\|^2 .
$$
Indeed the sum of all first-order terms $Q^j A Q^{m-1-j}$ is skew-adjoint and gives zero for real $f$. In the remainder bound each $P^j-Q^j$ by $j\delta$ in norm. Both P and Q are contractions by stationarity.

Use $t=3/7$, and write the upper polynomial from above as $u+\beta x+\gamma x^2$. For D keep the fixed tangent to $x^{t-1}$ at $c=486/1440$, multiplied by $x$, giving $v x+w x^2$ with $v=(2-t)c^{t-1}$ and $w=-(1-t)c^{t-2}$. The value
$$
 v m_D+w b_D-u n-\beta m_S-\gamma b_S
$$
is nonpositive for Q but greater than 25 for the recorded P. The two coefficients $\beta,v$ are positive and $\gamma,w$ negative. The coefficients obey $0<\beta+v<9/2$ and $0<-\gamma-w<4$. Thus $25<n(91\cdot9/2+378\cdot4)\delta^2$, which gives the stated result. [Exact arithmetic](ticks.py) encloses all powers by comparing integer powers of rationals.

## A separate test for unequal elapsed durations

In a different model let the two gaps have arbitrary correlated positive durations $T_1,T_2$, jointly independent of the equilibrium process, which now has a continuous reversible Markov semigroup. Absolute lengths may vary without bound. Suppose the longer gap is at most **1.18 times** the shorter in every window.

For a spectral rate $E$ let $x_i=e^{-E T_i}$. Average the two single-gap laws equally. Their first moments give the measured single-gap column. Their averaged second moments are the measured double-gap column **plus** the integral of $(x_1-x_2)^2/2$. At exponent $1/2$ the averaged half-gap kernel is a positive transition, so the same upper and lower bounds apply. Increasing the second moment for S can only lower the upper bound since the quadratic coefficient is negative. For D the averaged second moment must exceed 494.56.

For $R=59/50$ we have $|x_1-x_2|\le\max_{0\le x\le1}(x-x^R)=(R-1)R^{-R/(R-1)}<0.06082$. The measured double-gap contrast therefore has to exceed $494.56-4608(0.06082)^2/2>486.03$. The [replay](ticks.py) uses a tighter enclosure and obtains more than 486.04. The recorded 486 fails. A larger ratio need not be sufficient to fit these data. This last comparison uses exogenous durations and does not assume the state-dependent receipt rule above.

Run `python3 -IBS ticks.py` here. The mathematical exclusions concern a stationary explanation of a prepared census. They do not convert a receipt into seconds or give an energy or autonomous oscillation.
