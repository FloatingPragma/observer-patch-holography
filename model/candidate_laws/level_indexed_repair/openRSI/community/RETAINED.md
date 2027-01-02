# Can a finite batch distinguish the two-source example despite drift?

**2a · Proposed test for [PC-011629](https://openrsi.foundation/openrsi-physics/commons/p/PC-011629/).** At half relay success the [two-report experiment](TWO_LIMIT.md) with $t=1/3$ has a count test with the following guarantees for a single batch of $2^{32}$ attempts on each side.

* Any classical strategy described below passes for the quantum target with probability below **0.5%**.
* With ideal independent copies of the specified quantum apparatus and fair independent erasure, the probability of missing the signal is below **0.5%**.

The batch size is a sufficient bound. The calculation uses ten counts. It does not simulate billions of attempts or supply laboratory data.

## Which records to compare

Use the [hidden uniform matching protocol](MATCHING.md#what-the-observers-must-do) with **two** settings at each wing. Preassign all identifiers and fix the batch size and the test before collecting data. Alice and Charlie use independent fair bits for settings, fresh at every trial. Each commits its outcome before its next setting. Record a predetermined zero for a missing wing reading. Keep every slot. Bob takes a fresh independent uniform permutation of one input list to pair his systems. Measure each assigned pair together. Record both identifiers and star, circle or erasure. A missing relay answer counts as erasure. Verify the bijection when comparing books. Abort without claiming a result for a broken assignment.

Keep the laboratories isolated throughout. The entire assignment must stay hidden from both wings, including through timing. Bob must have no access to either sequence of choices. Each wing uses its own local order. The comparison needs no common clock. Permuting recorded answers after measuring different pairs would invalidate the quantum prediction.

Under the classical hypothesis all device randomness can be sampled together in advance, independently of the settings and permutation. Even shared initial randomness and coordinated drift are allowed. Given this randomness, a wing can use its slot and its own past settings and answers to choose its response to either current setting. Bob can use all device randomness and the entire permutation to assign every report and failure. The power guarantee assumes independent ideal quantum pairs, storage, switching, measurements and erasures as specified. The classical guarantee needs neither independent errors nor repeated identical preparations.

## The ten counts

Write $x,x'$ for Alice's answer at her first or second setting and $y,y'$ for Charlie's. Count only events with the indicated setting choices. The first six counts require a retained star. The final four include all relay outcomes, with the other wing unrestricted. For every row put $w=X/(qn)$ where $X$ is its count and $n=2^{32}$. Use the known probability $q$ of choosing the indicated settings, even if actual setting frequencies differ.

| Row | Event | $q$ | Direction $\sigma$ | $m$ for test | $m'$ for power |
|---|---|---:|---:|---:|---:|
| $Z$ | $x=y=1$ | 1/4 | −1 | 50 | 71 |
| $H$ | $x=y'=1$ | 1/4 | +1 | 50 | 71 |
| $K$ | $x'=y'=1$ | 1/4 | −1 | 307 | 434 |
| $V$ | $x=y=0$ | 1/4 | +1 | 2 | exact zero |
| $R$ | $x'=1,y=0$ | 1/4 | −1 | 101 | 142 |
| $S$ | $x'=1,y'=0$ | 1/4 | +1 | 89 | 126 |
| $a$ | $x=1$ | 1/2 | +1 | 1280 | 1280 |
| $a'$ | $x'=1$ | 1/2 | +1 | 8192 | 8192 |
| $b$ | $y=1$ | 1/2 | +1 | 1280 | 1280 |
| $b'$ | $y'=1$ | 1/2 | +1 | 1348 | 1348 |

Take $k=2$ for the first six and $k=1$ otherwise. Assign each row the adjusted value

```math
 w\left(1+\frac{\sigma}{2(m-1)}\right)+\frac{8\sigma k m}{qn}.
```

Use those values in the three expressions
```math
 D=(Z-H+R-S-V,\quad R-S-V,\quad K-H-V).
```

For $t_i=113,120,854$ respectively set $C_i=\max(0,D_i(1-1/(2t_i))-8t_i/n)$. Claim a signal only if

```math
 \frac{C_1+C_2}{a}+\frac{C_3}{a'}-\max(b,b')>0.
```

Run `python3 -IBS retained.py` here. The [rational replay](retained.py) provides `indicators` for matched records and `score` for the ten totals in this order. The caller must verify matching and the experimental conditions. A positive score is a rejection of the specified classical hypothesis at this single planned test.

## Why the classical rejection probability is small

### Random settings with local memory

Freeze each wing's response list at the history actually reached just before each choice. Call $L$ the number of occurrences of the event evaluated on those lists and Bob's assigned reports, ignoring the setting indicators. The random $L$ can depend on both setting strings. We show

```math
 \mathbb E\exp\left(\frac{uX-L\log(1-q+qe^u)}{k}\right)\le1
```

for any fixed real $u$. Condition first on all device randomness and the permutation. For a single wing, eligibility is known before each choice. Each eligible contribution is thinned by one fresh fair bit. Multiplying the conditional exponential identities gives the bound with equality for $k=1$.

For a joint event let $Y$ count eligible pairs satisfying Charlie's required choice, irrespective of Alice's choice. Set $f(u)=\log((1+e^u)/2)$. Holding Charlie's entire setting sequence fixed, Alice's local order gives $\mathbb E\exp(uX-f(u)Y)=1$. Conversely, with Alice's sequence fixed, Charlie's local order gives $\mathbb E\exp(f(u)Y-f(f(u))L)=1$. Remove the extra conditioning in each identity and apply Cauchy–Schwarz to the square roots. The intermediate count cancels, and $f(f(u))=\log((3+e^u)/4)$ as required. No order on the pairs has been imposed.

Put $e^u=1-\sigma/m$. Use $\log(1+v)\le v$ and $\log(1+v)\ge v-v^2/(2(1-|v|))$ for $|v|<1$, the latter by the logarithm series. Exponential Markov gives the stated adjusted upper limit on $L/n$ when $\sigma=1$, or lower limit when $\sigma=-1$, except with probability at most $e^{-8}$ per row.

### From lists to products

At the level of these frozen lists the three unadjusted expressions for $D$ bound from below the fractions of pairs with respective lists

```math
 (10,10),\qquad (11,01),\qquad (01,11).
```

This follows on each pair separately by the [zero-or-one score](TWO_LIMIT.md#three-necessary-products), or by checking the 32 binary possibilities including the retained star indicator. The difference of the two double-one events with Alice primed equals the opposite difference of the events with Charlie zero. Counting these rarer events $R,S$ reduces the allowance needed for errors. Every adjustment used in $D$ decreases the bound on the simultaneous good event.

Now condition on the device randomness and **both** complete setting sequences. The frozen lists are fixed independently of the permutation. For each specified list pair let $M$ count its matches under the permutation, ignoring Bob. Write $P,T$ for the two list fractions. For $v>0$,

```math
 \mathbb E(1+v)^M\le (1+Tv)^{nP}\le e^{nPTv}.
```

Indeed, expand the product over the $nP$ positions. The probability all positions in a subset of size $j$ hit the required Charlie list is at most $T^j$ by sampling without replacement. With $v=1/t_i$ and $\log(1+v)\ge v-v^2/2$, Markov implies $PT\ge C_i$ except for the preceding row errors or a further event of probability at most $e^{-8}$ per pair.

To finish, denote the actual list fractions by $P_{ij},T_{ij}$, where the subscripts give that wing's two bits. The adjusted marginals are upper bounds. Thus

```math
 \frac{C_1+C_2}{a}
 \le\frac{P_{10}T_{10}+P_{11}T_{01}}a
 \le\max(T_{10},T_{01}),\qquad
 \frac{C_3}{a'}\le T_{11}.
```

The sum is at most $\max(b,b')$. The adjusted denominators are positive even at zero counts. A union bound gives at most $13e^{-8}<0.005$ for false rejection.

## Why the specified quantum apparatus is detected

The ideal pairs are independent even conditional on the selected permutation. For each count $X$ use its binomial law with parameter $q\mu$, where $\mu$ is the corresponding target probability conditional on the required settings, including erasure. Different counts need no mutual independence. With $e^u=1+\sigma/m'$ we have $\mathbb E e^{uX}\le\exp(nq\mu\sigma/m')$. The same logarithm estimates bound $w$ in the adverse direction by

```math
 \frac{\mu+8\sigma m'/(qn)}{1-\sigma/(2(m'-1))}.
```

For $\sigma=1$ this is an upper bound, otherwise a lower bound. Use zero for $V$, which vanishes exactly in the target. The probability that any of the other nine bounds fails is at most $9e^{-8}<0.005$. Substitution in the test is monotone in each indicated direction. The replay computes $\mu$ from the [four-qubit projections](two_limit.py) and verifies that even these adverse values give a score above 0.0001258.

This calculation does not certify isolation, random choice, storage or detector performance. In particular a local book that leaks the pairing through waiting times would defeat the permutation argument. The physical comparison remains open.
