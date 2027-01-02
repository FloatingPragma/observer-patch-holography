# What 33 can predict at the next comparison

**2a and 2b · calibration of the contact instrument.** On four schedules the seven probabilities at a single comparison agree with the principal minors of the paid work matrix. Take just those comparisons at which 96 and 0 alone are marked. **One more bit already in 33's book predicts the entire next contact set.** Pooling the two cases over a full cycle gives a conditional distribution separated from every single fermionic Gaussian occupation prediction by more than 0.35 in total variation. This holds even if the proposed update allows pairing.

[Replay](next.py) · [Measured prefixes and period proof](CALLS.md) · [Independent work measurements](ADVANCE.md) · [Reference law](../../../../SPEC.md)

## A forecast before the next grant

Use the [same preparation](CALLS.md#local-decisions-and-the-comparison-at-33) on level-indexed repair v0.1, Level 2 seed 1492 after settlement, both receipt priorities. The laboratory replaces specified collector payments at 1, 37 and 7. Only one unit moves at a time. Consecutive completed trials are ordered on 33's own book. There is no calibration of elapsed time here. This is a new comparison of existing records.

Write the three contact bits $M$ in call order 96, 38, 0. At each completion they mark the last called door $J$ and the branches whose most recent calls returned. A return at 96 or 0 forces a loss on its very next call. Indeed, before issuing again to 33 that worker must issue to collector 136, and replacements are unavailable there. A loss in a child branch can only end that call earlier. No other branch can fund the worker between calls.

Select $M=101$. There are exactly two possibilities.

* $J=0$ names worker 0. The most recent call to 96 returned. The next call is to 96 and must fail. The next report is $100$.
* $J=96$. The most recent call to 0 returned. If 38 now fails, 0 retains its mark. If 38 returns, 0 must fail and receives the outgoing mark. Either way the next report is $011$.

In D2, the first examples on 33's issue count after settlement are 12 to 13 and 22 to 24, respectively. The replay decodes 33's local issues and receipts, discards the last cut as a predictor and checks **every** such transition. The same implication holds across the period boundary. Thus the complete-cycle counts are the two current report counts with $(J,Y)=(0,\{96\})$ and $(96,\{0\})$, where $Y$ is the set of last returns. The long cycles are inferred from [verified periods](CALLS.md#what-was-run-and-what-follows-exactly).

## A separate numerical prediction from work

Let $p$ be the conditional fraction with successor $100$, one vote per selected trial. Read $G$ from the [four independent sets of purchases](hull.py). With $i,j,k$ distinct, form
$$
 r_i=G_{ii}-G_{ij}G_{ik}/G_{jk},\qquad
 x_i=\frac{r_i}{1-r_i},\qquad
 \widehat p=\frac{x_{96}}{x_{96}+x_0}.
$$
Indeed the work matrix is diagonal with entries $r_i$ plus a rank-one term with nonzero off-diagonals. The subtraction removes that term. In the [joint work prediction](CALLS.md#what-was-run-and-what-follows-exactly) the two selected report weights have ratio $x_{96}:x_0$. The forecast uses no successive-trial frequencies. The controls below preserve the branch rates of the corresponding work survey.

| Schedule | Prefix $100,011$ | Implied cycle $100,011$ | $p$ | $\widehat p$ | Minimum TV |
|---|---:|---:|---:|---:|---:|
| A2 | 85, 100 | 514350, 757809 | 150/371 | 150/371 | 0.3522410035 |
| B | 69, 74 | 124644, 134514 | 442/919 | 442/919 | 0.4028071230 |
| C | 58, 54 | 4023800, 3796384 | 16225/31533 | 16225/31533 | 0.4055486762 |
| D2 | 77, 108 | 251328, 364650 | 224/549 | 224/549 | 0.3548409297 |
| A | 78, 115 | 51286, 76072 | 25643/63679 | 150/371 | 0.3510978098 |
| D | 70, 114 | 83028, 120428 | 111/272 | 224/549 | 0.3548925128 |

The two-case forecast using $J$ passes all ten schedules. The work forecast for their proportions also misses Dp, Dm, Dp3 and Dm3. The time order of the replacement decisions therefore matters for this fraction. The four matches reuse the already checked joint tables. The successive readings test the extra implication about the next trial.

## A sharp distance bound allowing pairing

Test a proposed description in which the **conditional** three-mode occupation output given $M=101$ satisfies fermionic Wick factorization. Any sharp measurement and evolution claimed to leave a single such output for that result has this consequence. The proof needs only the fourth moment of the final pair. No quantum detector or state has been inferred from the books.

Let $Q$ be a candidate output and set
$$
 a=Q(100),\quad b=Q(011),\quad c=Q(000),\quad d=Q(111),
 \quad u=Q(*10),\quad v=Q(*01).
$$
For the final two modes $i,j$ write $n_i=f_i^\dagger f_i$. Wick factorization and the anticommutation relations give
$$
 (a+c)(b+d)-uv=\operatorname{Cov}(n_i,n_j)
 =|\langle f_i f_j\rangle|^2-|\langle f_i^\dagger f_j\rangle|^2.
$$
The pair annihilator connects only $111$ to $100$ and $011$ to $000$. Positivity bounds each matrix element in modulus by the geometric mean of its two diagonal probabilities, also for a reduced output. Hence
$$
 (a+c)(b+d)-uv\le(\sqrt{ad}+\sqrt{bc})^2,\qquad
 (\sqrt{ab}-\sqrt{cd})^2\le uv .
$$
It follows that $2\sqrt{ab}\le 2\sqrt{cd}+2\sqrt{uv}\le1-a-b$, or
$$
 \sqrt a+\sqrt b\le1.
$$
For a Hermitian determinantal model without pairing, the measured covariance $p(1-p)>0$ alone already contradicts the required nonpositive covariance.

Put $m=\max(p,1-p)$. Total variation from the observed law is $1-\min(a,p)-\min(b,1-p)$. To maximize the overlap, clip the square roots of $a,b$ at $\sqrt p,\sqrt{1-p}$ respectively. The sum of their squares is maximal on the segment where their sum is one. By convexity it is maximal at an endpoint. The endpoint filling the larger target gives $m+(1-\sqrt m)^2$, since $\sqrt m+\sqrt{1-m}\ge1$. Consequently
$$
 \min_Q d_{\rm TV}=2(\sqrt m-m).
$$
The minimum is attained even with a real determinantal kernel. In the first two modes take the rank-one projection onto $(\sqrt t,\sqrt{1-t})$. Independently occupy the third with probability $1-t$. Then $a=t^2$ and $b=(1-t)^2$. Set $t=\sqrt m$ if $p=m$ and $t=1-\sqrt m$ otherwise.

## One extra bit suffices for every one-step comparison

For a fixed preparation, ask how much of the previous record must accompany $M$ if each reported class is to have **one** fermionic Gaussian occupation distribution for its successor. Allow a different output for each class. The lower bound above requires at least two classes for $101$ on these schedules. The following rule uses at most one additional bit for any $M$.

* One mark fixes the failed door $J$. For two marks report which of them was $J$.
* For three marks forget $J$. Every successor is the complement of $J$. Indeed the next two arms last returned and at least one of them is 96 or 0, which must now fail. The other arm stays marked even if it has yet to be called. For any proportions of $J$, use the rank-two projection $I-vv^*$ with $|v_i|^2=P(J=i\mid M=111)$. Its three size-two minors give exactly the required probabilities.

In the first case read the doors in the order after $J$, say $(i,j,J)$. Only $100,110,111$ can follow. The first door is always marked. For $J$ to be marked, both $i$ and $j$ must have returned in this trial. If $J$ too returns, one of $i,j$ fails on the next pass before $J$ is called again. Hence in that case all three stay marked.

For weights $a,b,c$ on these nested outcomes take the first mode occupied. On the last two use the number-conserving Gaussian with kernel
$$
 K=\begin{pmatrix} b+c & \sqrt{ac}\\ \sqrt{ac} & b+a \end{pmatrix}.
$$
Its eigenvalues are $1,b$. Before flipping the last bit the outcomes $101,111,110$ have probabilities $a,b,c$ by the diagonal entries and determinant. Exchanging creation and annihilation on that mode preserves the anticommutation relations and Wick's rule, so the flipped output is Gaussian allowing pairing. Without pairing the two final occupations must have nonpositive covariance, whereas these give $ac$. On the measured C prefix, $M=001$ fixes $J=0$ and gives counts $(36,8,55)$ for these three successors. This tests the difference even after the failed door is known.

The construction represents one conditional distribution at a time using its weights. It provides neither a common dynamical update nor a prediction of all those weights. [Longer histories](HISTORY.md) require their own comparisons.

## What remains distinguishable

Any exact mixture of Gaussian predictions here needs at least two components. With no probability outside $100,011$, every positive-weight component must itself have that support restriction, and the bound forces it to select just one of the two outcomes. Retaining which of the two doors $J$ named supplies exactly this distinction. Each deterministic output can be represented by a diagonal projection. This suffices for this selected transition only.

A calculation which averages separately updated histories, resolves $J$, stops adaptively or uses an interacting channel need not obey the single-output premise. The comparison excludes no such general account. It supplies no independent phase reference. Conjugating every amplitude and instrument preserves real outcome probabilities even with grants selected from previous recorded outcomes. A phase-sensitive comparison would have to fix an instrument independently of this conjugation freedom. The result addresses the information required for this conditional prediction. The emergence of quantum probabilities, the physical identification of the modes and a gravitational response remain open.

Run `python3 -IBS next.py`. The replay checks the two archived priorities against both sets of purchases. Minimum distances in the table are rounded down within $10^{-10}$.
