# Exact first-tick probabilities through twice the memory size

**[Physics Commons PC-005056](https://openrsi.foundation/openrsi-physics/commons/p/PC-005056/) · partial result.** A classical device gets the same request on every use. It has d internal states and one fixed joint law of the next state and output bit at each state. Allow any starting distribution. Write $P_d(N)$ for the maximum probability that the first 1 occurs on use N. For positive real x put $c_x=(x/(x+1))^{x+1}$.

**Theorem.** For every positive integer d,

$$
 P_d(N)=1\quad(1\le N\le d),\qquad
 P_d(N)=c_{\lfloor d/(N-d)\rfloor}\quad(d<N\le2d),\qquad
 P_d(N)<1/4\quad(N>2d).
$$

For example with 18 states, the exact values at uses 19, 20, 24 and 36 are $c_{18}$, $c_9$, $c_3$ and $1/4$. With four states at use six the answer is $8/27$.

[Qian](https://github.com/OpenRSI-Foundation/physics-commons/issues/7752) obtained the dimension bound $c_d$ at all $N>d$. [Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/9178) compared arbitrary words through deterministic complexity four. Here the exact benchmark for $d<N\le2d$ is attained by the enhanced multicyclic family in [arXiv:2104.02467, Appendix B](https://arxiv.org/abs/2104.02467). This proves optimality on that band. The comparison for all words of deterministic complexity N remains open in general. Beyond the band we give a strict ceiling, leaving the exact value open in general.

**Beyond twice the memory.** When [each two zero cycles intersect](INTERSECT.md), the exact peak at every $N>d$ is $q^q/(q+1)^{q+1}$ with $q=\lfloor(N-1)/d\rfloor$. This also gives the optimum within the equal-block enhanced multicyclic family at every $N>2d$. General devices can have more complicated cycle intersections.

**Comparing records.** The [four-run proof](FOUR.md) including [one missing state](FOUR_SINGLE.md) gives the single-tick comparison on this band for every binary word with at most three changes of bit. The [three-run table](ATTAIN.md) decides exactly when equality holds. For longer words the [suffix tests](CUTS.md), [second cut](HIGH.md) and [half-probability lemma](HALF.md) give 616 comparisons on full records at 19. [Splitting after the first wait](REMAINDER.md) adds 60 strict cases. The [three equally spaced ticks](THREE_TICKS.md) give an independent argument on 35 of the 60 and settle a family of six-run comparisons.

[Exact replay](check.py) · [Several-jump polynomial](several.py) · [The small jump sum](CYCLES.md) · [First 100 answers at 19](RECORDS.md)

## Attaining the value

Up to d uses a deterministic chain suffices. For $g=N-d$ between 1 and d put $r=\lfloor d/g\rfloor$. Use r successive blocks of g states each and a final chain of $d-rg$ states. Walk through all d states in order. At the last state of each block repeat that block with probability $1/(r+1)$, otherwise advance. Emit 0 on every move except the final advance out of the last state, which emits 1 and may lead anywhere. Exactly one repeat gives the target. Its probability is

$$
 r\frac1{r+1}\left(\frac r{r+1}\right)^r=c_r .
$$

## Conditioning on a path of last departures

Use the matrix Q of zero-emitting transitions. First suppose all entries are positive and each row sum is strictly less than one. General machines follow by a limit. A strict upper bound in the last range will have uniform slack for fixed d and N.

Use [Qian's last departures](../README.md#a-conditional-single-tick-bound). Take the last departure from the starting state through the first tick, then the last departure from its successor, and continue until that tick. This specifies k distinct states S in order. Write U for their complement. Before the final departure at each state there is an arbitrary list of zero-output excursions back to it avoiding all earlier states of S. After conditioning on this ordered path, the excess over k uses has probability generating function $G(z)/G(1)$, with

$$
 G(z)=\frac{\det(I-zQ_U)}{\det(I-zQ)}=\exp\left(\sum_{j\ge1}L_j z^j\right),
 \qquad L_j=\frac{\operatorname{tr} Q^j-\operatorname{tr} Q_U^j}{j}.
$$

Here $Q_U$ is the principal submatrix, and the empty determinant is one. Indeed each list contributes the return series at the current state i in the remaining matrix B, namely the diagonal entry of $(I-zB)^{-1}$ at i. The cofactor formula telescopes. Expanding log determinants gives the second expression. Each $jL_j$ is the weight of rooted closed walks of length j visiting S. The series converge at one by the row sum assumption.

It suffices to bound the mass at **any positive excess m** by $c_r$ with $r=\max(1,\lfloor d/m\rfloor)$, strictly for $m>d$. Indeed $m=N-k\ge N-d$ and $c_x$ is increasing. The proof below is conditional on the ordered path and uniform over its transition probabilities.

## The small jumps and the jump of size m

Put

$$
 \lambda=\sum_{1\le j<m} L_j,\qquad u=L_m,\qquad
 R=[z^m]\exp\left(\sum_{1\le j<m} L_jz^j\right).
$$

The unnormalized mass is $u+R$. If $\lambda>0$, draw an infinite list of independent jumps with law $L_j/\lambda$ for $j<m$. Then R is the expectation of $\lambda^l/l!$ if the sum first hits m on jump l, with zero on a miss. Positive jumps give at most one hit, and $l\ge2$. For $\lambda=0$ put $R=0$.

* If $\lambda<1/5$, the [cycle argument](CYCLES.md) gives the claim, with uniform slack when $m>d$.
* For larger $\lambda$ we use repeated closed walks. Write $\rho=d/m$. For any j and integer $h\ge1$, concatenating h walks rooted at the same state gives

$$
 hjL_{hj}\ge d(jL_j/d)^h .
$$

The right side follows by convexity over d possible roots. Cutting at multiples of j recovers the walks. Apply this with $j=m$ and sum over h to obtain $\log G(1)\ge\lambda-\rho\log(1-u/\rho)$. In particular $0\le u<\rho$, and

$$
 p_m=\frac{u+R}{G(1)}\le e^{-\lambda}(u+R)(1-u/\rho)^\rho .
$$

For fixed u the last power is nondecreasing in $\rho$.

## Intermediate sum

For $1/5\le\lambda\le\sqrt{2}$ we have $R\le A=\lambda^2/2$ from the jump list. Increase $\rho$ to $s=r+1$ and maximize in u. The stationary value $u=s(1-A)/(s+1)$ gives

$$
 p_m\le c_s e^{-\lambda}(1+A/s)^{s+1}<c_{s-1}.
$$

For the strict inequality, $c_s/c_{s-1}$ decreases by concavity of $\log c_x$, whose second derivative is $-1/(x^2(x+1))$. The factor $(1+A/s)^{s+1}$ decreases too, since $\log(1+A/s)\le A/s\le(s+1)A/[s(s+A)]$. It suffices to take $s=2$. The log of the ratio is convex in $\lambda$ on the stated interval. At the two endpoints the required inequalities are

$$
 (32/27)(101/100)^3<e^{1/5},\qquad 4<e^{\sqrt{2}}.
$$

The first four Taylor terms at $1/5$ and at $7/10$ suffice.

## Large sum

Let $\lambda\ge\sqrt{2}$. If $R\le1$, then $(u+R)e^{-u}\le1$ gives $p_m\le e^{-\sqrt{2}}<1/4$. For $R>1$ the bound decreases in u, and $e^{-\lambda}R\le 2/e^2$ since this is the largest Poisson probability at a specified count of at least two, over all means and counts. The maxima $l^l e^{-l}/l!$ decrease by the ratio test. This settles $\rho\ge2$ since $2/e^2<c_2$. Also $\lambda\ge3$ gives $e^{-\lambda}R\le(9/2)e^{-3}<1/4$, including count two by monotonicity past its maximum.

It remains to treat $\rho<2$, $\sqrt{2}\le\lambda\le3$ and $R>1$. Let a be the single-jump probability at $m/2$, zero for odd m. The chance of hitting m in two jumps is at most $B=a^2+(1-a)^2/2$, by pairing complementary sizes below and above the midpoint. Later hits have weight at most $\lambda^3/6$. Repeating a walk of length $m/2$ twice gives $u\ge\lambda^2a^2/(4\rho)$ when m is even. Thus with

$$
 w=\lambda^2a^2/8,\qquad T=\lambda^3/6+B\lambda^2(3-\lambda)/6
$$

we have $w\le u$, $R\le T$. First increase $\rho$ to 2, then decrease u to w. This gives

$$
 p_m\le e^{-\lambda}(w+T)(1-w/2)^2<1/4.
$$

For the last inequality [several.py](several.py) checks that $23040(\sum_{j=0}^6\lambda^j/j!-4(w+T)(1-w/2)^2)$ is positive on $[1,3]\times[0,1]$. Substitute $\lambda=(1+3x)/(1+x)$ and $a=y/(1+y)$ and clear $(1+x)^7(1+y)^6$. All 56 coefficients are positive, the smallest 3783. This gives uniform positivity even at the upper endpoints by dividing back, or taking limits in the corresponding Bernstein basis.

These estimates have strict slack for each fixed d and m in this range. There are only finitely many k for a given device size. Averaging the conditional estimates and using continuity of each finite record probability proves the theorem.
