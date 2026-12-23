# An exact tail check after reading the count

**2a · Observer measurements.** This is an exploratory reanalysis of [home 29's 212 positives](single.json). The [planned bound](SINGLE.md) remains 0.27972 radians, above half a step. We chose the following calculation after that result. Both use the same outcomes. They constitute one experiment.

## Why a binomial tail bounds unequal probabilities here

Let $X$ count positives in $n$ independent trials with mean count $\mu$. If $k>\mu+2$, the probability of at least $k$ positives is at most the ordinary binomial upper tail at rate $\mu/n$. Here is a proof sufficient for this range.

On the compact set of probability vectors with this sum, choose a maximizer with as few strictly interior entries as possible. For two entries $p,q$, let $S$ count the other positives. At fixed sum $p+q$ the only varying term in the upper tail is

$$
 pq\{\Pr(S=k-2)-\Pr(S=k-1)\}.
$$

If two interior entries differed, a positive coefficient would favour equalizing them. A nonpositive one would allow moving one to the boundary. Both contradict the choice. Thus all interior entries coincide.

For $0<\mu<n$ the maximum is positive, as the equal vector shows. A deterministic vector cannot attain it. If a boundary entry remains, pair it with an interior one. Now $S$ is a constant plus an ordinary binomial. Its support contains $k-2$ because success with positive probability is possible and the constant is at most $\mu$. If $k-1$ is in the support, the adjacent mass ratio gives $\Pr(S=k-1)<\Pr(S=k-2)$ since $k-1>\mathbb E S+1$. The same strict inequality holds if $k-1$ lies above the support. Equalizing the pair improves the tail, a contradiction. This proves the bound, including the trivial zero-mean case. For a smaller allowed mean, increase individual probabilities to the limit by monotonicity.

## Numerical implications

Use the [same slope and settings](SINGLE.md), with the numerical allowance rounded up to 0.000000234. With at least half the low step after the opening in the mean, the mean probability is below 0.082954. The [exact integer calculation](tails.py) bounds the tail at 212 by 0.000615. Even a mean probability of 0.08379 gives an upper tail below 0.001. Under this alternative procedure the corresponding upper endpoint for the mean angle after the opening is below **0.2562 radians**, just below $\pi/12$. The calculation supplies a second analysis of the fixed count. It cannot change which procedure was specified in advance.

There is also a shortfall against pure opening. For the ordinary forecast, the probability of 212 or fewer positives is between 0.005 and 0.0053 at the conservative lower reference rate. A restart, detector or stream discrepancy could change this comparison. The count alone neither singles out the opening point nor establishes a positive shift. The fresh draws are part of the apparatus. Both analyses assume independent signs.

**2b · Shared events.** The angular calibration still provides no independent elapsed time. The final law remains open.
