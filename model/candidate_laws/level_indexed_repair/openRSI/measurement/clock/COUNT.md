# A count can be independent of the preparation and still matter

**2a and 2b · A laboratory control.** Suppose the buyer sees just one sign after many writes. We can simulate [the missing question](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/joint_answers/balance/EFFECTS.md) exactly on all enrolled mixtures. The laboratory can draw the number of writes **before seeing any input**, with finite mean. Yet if the buyer also records that count, the joint frequencies cannot all be affine in the three calibrated coordinates. This gives a distinction between a measurement and a simulation of its marginal on this apparatus.

## A finite test of any proposed implementation

Write $Q=(5Z-4M)/8$ and ask for the positive frequency $(1+Q)/2$. Define $U_J$ as one third of pole $J+$ mixed with two thirds of $J-$. Compare independent draws from

$$
P(t)=(1-t)U_N+t\,(\rho_{Z+}+U_M)/2,\qquad 0\le t\le1,
$$

where $\rho_{Z+}$ denotes the positive Z preparation. At $t=2$ the extrapolated instruction weights are **still nonnegative**. The [replay](effects.py) finds only splits 5, 6 and 7 with weights $1/4,1/4,1/2$, all initial products positive and all orientations equal within product. The products give $Z=1,M=-1$. The requested probability extrapolates to $17/16$. This extra pool is a control on positive probabilities, outside the qubit preparation domain.

A protocol using at most $n\ge1$ independent writes gives a polynomial of degree at most $n$ on this line. Its value at 2 is at most one. Thus even agreement at $n+1$ distinct points in $[0,1]$ is impossible. More quantitatively, on the $n+1$ points $(1+\cos(j\pi/n))/2$ the worst absolute error must be at least

$$
\frac1{16\,T_n(3)}
$$

with $T_n$ the Chebyshev polynomial. The interpolation coefficients at 2 alternate in sign starting positive, by the signs of the node differences. Their absolute values sum to $T_n(3)$ by interpolating $T_n(2t-1)$. Apply the triangle inequality to the error at 2.

If the count is unbounded but recorded, the [range proof](RANGE.md) excludes the question too. More directly, if every joint outcome at count $n$ is affine, each extends as that same affine function to $t=2$. The sum of positive-event probabilities there cannot exceed one, even if the procedure never stops on some of the extra tickets. The sums at 0 and 1 would force $17/16$.

## How to simulate the answer when the count is hidden

On each fresh write choose setting 0 with probability $5/9$ and use its positive indicator, otherwise use the negative indicator at setting 4. The success probability is $p=(9+5Z-4M)/18$. Return a bit with probability

$$F(p)=(18p-1)/16.$$

On the calibrated ball $|5Z-4M|\le\sqrt{61}<8$, so $F$ is bounded away from zero and one there. The [analytic coin simulation theorem of Nacu and Peres](https://arxiv.org/abs/math/0309222) already permits an exact adaptive simulation. We give a construction with an **independently selected count** to isolate what the clock reveals. It is an existence proof. The cost bound can be large.

### An independent choice of sample size

Let an affine $F$ lie in $[\delta,1-\delta]$ on the promised closed interval of coin probabilities, for some $0<\delta<1/2$. Extend it to a $C^3$ function $f$ on $[0,1]$ valued in $[\delta/2,1-\delta/2]$. For nonzero slope $m$, outside each end taper the derivative from $m$ to zero over distance $\delta/(2|m|)$, using factor $1-10u^3+15u^4-6u^5$ at fractional distance $u$. Continue flat beyond. A constant needs no draws.

Set $a(x)=x(1-x)f''(x)$ and $c_n(x)=f(x)-a(x)/(2n)$. Write $B_n(p)$ for the expectation of $c_n(K/n)$ under $K\sim\mathrm{Bin}(n,p)$. For large enough $n$ the coefficients are in $[\delta/4,1-\delta/4]$ and $B_n(p)\to f(p)$ by concentration and continuity.

Compare $B_{2n}$ to $B_n$ by conditioning on $2nx$ successes in $2n$ draws. Let $Y$ be the success fraction among $n$ positions sampled without replacement. Then

$$
d_n(x)=c_{2n}(x)-\mathbb E[c_n(Y)\mid x],\qquad
|d_n(x)|\le Cn^{-3/2}
$$

uniformly, with $C=1+\|a\|_\infty+\|a'\|_\infty+\|f'''\|_\infty$. Indeed the conditional mean is $x$ and variance $x(1-x)/(2n-1)$. Pair the positions uniformly, choosing one entry from each pair by independent fair coins. Given the pairs, $Y-x$ is a sum of independent symmetric terms bounded by $1/(2n)$. Expanding its fourth power gives at most $3/(16n^2)$ in expectation, hence $\mathbb E|Y-x|^3\le n^{-3/2}$. The quadratic Taylor term for $f$ leaves only $a(x)[1/(4n)-1/(4n-2)]$ after the correction, and replacing $a(Y)$ by $a(x)$ costs at most $\|a'\|_\infty/(4n^{3/2})$. This proves the estimate.

Choose $n_0$ so that the coefficient bounds hold thereafter and $C n_0^{-3/2}\le\delta/8$. Put $n_k=2^k n_0$, $w_k=(\delta/4)(3/8)^k$ and $W=\sum_{k\ge0}w_k=2\delta/5$. Make the following random choice in advance.

* With probability $1-W$ take $n_0$ draws. At observed fraction $x$ return positive with probability $(c_{n_0}(x)-W/2)/(1-W)$.
* With probability $w_k$ take $2n_k$ draws. At fraction $x$ return positive with probability $1/2+d_{n_k}(x)/w_k$. The conditional expectation defining $d$ is a finite hypergeometric sum.

Both probabilities lie in $[0,1]$ since $2^{-3/2}<3/8$. The expected count is finite since $2(3/8)<1$. The output expectation telescopes from $B_{n_0}$ through the differences $B_{2n_k}-B_{n_k}$ to $f(p)$. Only the joint distribution of count and sign can expose the failure of affinity when both marginals pass.

## General strictly positive effects

For any finite qubit measurement with positive definite effects write the target frequencies as $p_i(1+v_i\cdot s)$ with $|v_i|<1$. Draw label $i$ with probability $p_i$. By the [two-write result](RANGE.md), a coin with probability $(1+\lambda v_i\cdot s)/2$ is available for fixed $\lambda=1/2$. Apply the preceding construction to undo this reduction in contrast on its promised interval. Accept label $i$ on success, otherwise try afresh. Total acceptance is $1/2$ on every preparation, so the reported label has the required law with finite expected cost. This last procedure can depend on previous outcomes through repetition.

This covers the strictly positive noisy measurements and nonempty parent effects of the [compatibility construction](../README.md#independent-calibration-errors) with positive noise and zero further errors, after zero effects are omitted. It simulates their outcome probabilities given a renewable source and supplied random choices. It does not implement the whole parent on a single quantum input. In particular, allowing arbitrary nonlinear joint records can also change which parents are available. The microscopic origin of the independent draws and the treatment of records available to the actual observer remain open.
