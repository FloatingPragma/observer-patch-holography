# Does the inward excess last?

Collection probabilities are conditional on the [Joint instrument](../README.md), its measurement updates and the Born detector.

**The funded home retains a higher average chance of collection.** For every nontrivial integer split of twenty halves on Duet Joint at level 0, the limiting probability lies strictly between uniform occupancy and the prediction from waiting longer in proportion to the inverse clock rate. All twenty personal clocks resolve the excess on four finite preparations. The final law remains open.

[First arrivals](README.md) · [Plan](LATE_PLAN.md) · [Average](mean.py) · [Finite flights](late.py) · [Records](late.gz) · [Checks](test_mean.py)

## 1 · Substrate

Use the same strict repairs, collection at 5, assignments and odd launch as for the first arrivals. Every home has one incident squared writing and the reserve floor after debit except for the source's $D$ additional halves. The packet carries $20-D$. Withdraw it after an actual collection. This is a new release on each of the six bookings.

## 2a · Observer measurements and effective fields

### A finite calculation of the infinite mean

Let $S$ exchange opposing contact slots, fix the even idle slot and negate the odd one. At each home reflect about the [Joint direction](../README.md) $v_i$. Denote the direct sum of those twenty reflections followed by $S$ by $U$. On each of the six shells at equal contact distance from the deposit put $v_i$ at every member, with coefficient the inverse square root of the shell size. Call the resulting six orthonormal columns $V$. Put $M=V^t S V$.

The shell sizes are $1,3,6,6,3,1$. Towards the next shell the neighbour counts are $3,2,1,1,1,0$, towards the preceding shell $0,1,1,1,2,3$. The [check](test_mean.py) enumerates these counts for every source. Each rate depends only on the shell. Thus the local projections of $SV$ onto the twenty directions have equal coefficients within each shell. The same holds for the uniform odd launch $x$. Reflection on this subspace acts as $2VV^t-I$. The resulting dynamics stays in the span of $x,V,SV$.

The matrix $M$ is real symmetric tridiagonal with positive adjacent entries. An eigenvector is determined by its first entry and the recurrence, so the eigenvalues are simple. For a paid packet both idle components are positive at each home. No nonzero $Vh$ is fixed or negated by $S$, so all eigenvalues lie strictly between −1 and 1.

For a real unit eigenvector $h$ with eigenvalue $\lambda$, put

$$
e_h=\frac{(I+S)Vh}{\sqrt{2(1+\lambda)}},\qquad
o_h=\frac{(I-S)Vh}{\sqrt{2(1-\lambda)}}.
$$

These form orthonormal planes. On each plane $U$ is a rotation with cosine $\lambda$. Since $Sx=-x$, the launch has only the odd coefficient $\sqrt{2/(1-\lambda)}\,h^t z$ with $z=V^tx$. The remaining vector

$$
b=x-(I-S)V(I-M)^{-1}z
$$

is orthogonal to all planes, has $Sb=-b$ and is fixed by $U$. In the mean over stops, products between different frequencies vanish by the finite geometric sum divided by its length. Within each plane squared sine and cosine average to one half.

Let $P$ keep the five slots at the source. Write $C_\pm=V^t(I\pm S)P(I\pm S)V$ and let $\Pi$ retain the diagonal in the eigenbasis of $M$. Summing the plane contributions gives the limiting collection probability

$$
\|Pb\|^2+\tfrac12 t^t\left[
\Pi(C_+)(I+M)^{-1}z+\Pi(C_-)t\right],
\qquad t=(I-M)^{-1}z.
$$

The [calculation](mean.py) uses 256-bit ball arithmetic. By interpolation on six distinct eigenvalues, the diagonal matrices in that basis are exactly the polynomials of degree at most five in $M$. Project $C$ onto these powers by solving the six normal equations with entries $\mathrm{tr}(M^{i+j})$ and right side $\mathrm{tr}(M^i C)$. This avoids rounding eigenvectors or choosing a time cutoff.

### What changes with the clock?

The finite controller uses each home's 12288 ordered replies from the [independent survey](CLOCK_PLAN.md). Each question permits one exchange of the packet on a matched copy. Choose uniformly among the stops that follow a personal ready answer. The coupling of a question to an exchange is supplied. The twenty tapes come from different homes. They need no shared time origin.

For the limiting comparison extend the stationary upper-hand questions independently of the flight. The ready indicators $L_n$ at that home have constant probability $p>0$ and independent draws. For any deterministic arrival probabilities $a_n$ in $[0,1]$, the fourth moment of $\sum_{n\le N}(L_n-p)a_n$ is at most $N+3N^2$, by expanding and keeping terms with indices repeated. Thus the probability of deviation above $\epsilon N$ is summable in $N$. Applying this for a sequence of positive $\epsilon$ tending to zero, and also to $a_n=1$, gives almost surely

$$
\frac{\sum L_n a_n}{\sum L_n}-\frac1N\sum a_n\longrightarrow 0 .
$$

This proves equality of the limiting means on all twenty stationary clocks. It would not justify selecting replies influenced by the packet.

## 2b · Shared readings

For each $D=1,\ldots,19$ the interval calculation establishes

$$
1/20 < \overline P_{\rm source} < 1/(1+19e^{-D/64}).
$$

The upper expression assumes equal entries at every home and a mean residence inversely proportional to the personal ready rate. The nineteen means increase strictly over those splits. At $D=0$ the homogeneous launch gives equal home probabilities. At $D=20$ the odd component decouples and the packet stays uniform. Both give $1/20$.

| Deposit | Home | Limiting probability | Range of observed fractions over controllers |
| ---: | ---: | ---: | ---: |
| 4 | 7 | 0.05119781 | 0.05115 to 0.05125 |
| 8 | 16 | 0.05174713 | 0.05169 to 0.05177 |
| 12 | 8 | 0.05196710 | 0.05188 to 0.05204 |
| 16 | 17 | 0.05224252 | 0.05217 to 0.05231 |

The finite detector counts are multinomial draws at resolution $2^{26}$ per controller on a fixed preparation. All 80 intervals in the four rows lie above 0.05. All 40 control intervals contain it. The exact binomial tails are 0.01/240. Each of the six actual withdrawals agrees with the early prediction. The simulations sample the finite claim only. The exploratory infinite calculation suggested the direction before the test.

A persistent occupancy excess differs from a sustained inward flow. On a closed set of homes the net inward probability over $N$ exchanges telescopes to the change in its total probability, bounded by one. The mean net flow tends to zero. A local material wave with the Joint prices gives the entire effect. The measurement supplies no independent physical metric or gravitational acceleration.

## Replay

The OPH Python extension ran from the [Collider checkout](https://github.com/muellerberndt/large-defect-collider/tree/b07fd7d1359da63afd2a4ce163e7583ede3d5e72). It executes the full flight through the final stop. Windows and Linux gave decompressed SHA-256 `623c57b0f78eb4bf2873a3196d0f055fbed4dbe2e493d7be0089587bb4f0a969`.

~~~sh
python -B -m model.candidate_laws.duet.experiments.duet_joint.front.late
python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/duet/experiments/duet_joint/front/test_mean.py
~~~
