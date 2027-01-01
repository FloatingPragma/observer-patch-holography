# Can the recorded order supply a time scale?

**2b · [Replay](order.py) · [Complete sphere records](../../fixtures/README.md)**

When the observers compare their books, how many events can they put in one chain? How many others can have no recorded order relative to one particular event? A short universe makes the first count hard to explain by independent volume sampling. A long one makes the second hard to explain. On these books **no duration makes both counts typical** under the two static models below.

Bo Chen's [PC-3956 reconstruction](https://github.com/OpenRSI-Foundation/physics-commons/issues/4265) estimates time separation from an order under geometric and sampling hypotheses. Its [probabilistic theorem, section 1](https://github.com/bochencs/pc3956-curved-spacetime-slab-recovery-finite-causal-order/blob/2f12ffe205f103a62810a5998969e3c320f45e53/PROOF.md) starts from Poisson sampling with known intensity per unit spacetime volume. We test a proposed identification of the samples with observer records. The bounds here are separate deductions. They neither test every geometry in that theorem nor require its estimator.

## What the observers count

Use all working books on each complete sphere of release `20261227-lir-v1`, placement 1, seed 1477, stock 4, ordinary priority. Match the two sides by link, ordinal and payload. Use the [specified entry order](../../SPEC.md#observer-notebooks-and-agreement). Each entry follows the preceding entry on that book. Each receipt follows the original issue. Take the transitive closure. Count no opening or forwarded copy as an extra event.

First retain all original entries, treating issue and receipt as distinct events including issues to collection. Then retain just the receipts, one per working payment. Preserve order through omitted entries. In particular this second comparison neither merges a send with a receive nor imposes a shared time on them.

For $n$ retained events let $K$ be the largest chain size and $D$ the largest number incomparable with one event. The two witnesses below give the home and the **local version** at a longest chain's end and at a maximum of the second count. The receiver clock counts credits only.

| Level | Selection | $n$ | $K$ | $D$ | Chain end | Witness for $D$ | Split $s$ | Bound on joint tail |
|---|---|---:|---:|---:|---|---|---:|---:|
| 0 | Entries | 6,254 | 473 | 948 | 32 v109 | 36 v47 | 77 | $10^{-250}$ |
| 0 | Receipts | 3,070 | 242 | 433 | 32 v108 | 33 v58 | 54 | $10^{-33}$ |
| 1 | Entries | 154,510 | 3,315 | 8,074 | 154 v467 | 156 v286 | 279 | $10^{-2755}$ |
| 1 | Receipts | 77,018 | 1,748 | 4,053 | 154 v466 | 156 v286 | 199 | $10^{-805}$ |

For example, the final two witnesses on the receipts row are at credits 232 and 142 of observers 154 and 156. Neither clock measures the ratio $s$. The calculation uses that an event's past on any book is a prefix. Combine predecessor prefixes by taking the larger count on each book. Sweep backwards for future suffixes. Subtract both totals and the event itself from $n$. A second calculation of the chain length in reverse and equality of the two comparable-pair totals check the sweeps.

## Which physical assumption does this test?

Assume the retained events, conditional on their number, are independent samples from uniform spacetime volume. Assume the recorded order gives **all and only** their causal comparisons. Use the metric $-dt^2+g$ with fixed compact spatial geometry over duration $T$, in units with light speed one. Let $L$ be the cube root of spatial volume and $a=T/L$. Require

$$
\frac{\operatorname{Vol}(B_r(x))}{L^3}\le \frac{4\pi r^3}{3L^3},
\qquad \operatorname{diam}\le 5L/4.
$$

A flat cubic three-torus qualifies by projecting a Euclidean ball and using diameter $\sqrt3 L/2$. A round three-sphere of radius $R$ qualifies because $\sin u\le u$ in the radial volume integral up to the antipode, $L^3=2\pi^2R^3$ and $\pi R/L=(\pi/2)^{1/3}<5/4$. Larger balls are the whole sphere. The slab time coordinate belongs to this proposed model alone.

**Chain.** For an ordered list of $k$ distinct sample labels integrate over increasing times $0<u_1<\cdots<u_k<1$, in units of $T$. Given the preceding point, each next spatial point must lie within radius $T(u_{i+1}-u_i)$. The integral of the product of the cubed internal gaps over this simplex is $6^{k-1}/(4k-3)!$, by the Dirichlet integral with two free end gaps. Summing over the $(n)_k=n!/(n-k)!$ lists gives

$$
\Pr(K\ge k\mid n)\le U_a(k)=\frac{(n)_k(8\pi a^3)^{k-1}}{(4k-3)!}.
$$

**Incomparables.** Conditional on the central point, every incomparable point lies within one spatial diameter in time on either side. The fraction of times available is at most $5/(2a)$. Choose the centre and any $d$ neighbours to get

$$
\Pr(D\ge d\mid n)\le V_a(d)= n {n-1\choose d}\left(\frac5{2a}\right)^d .
$$

For any fixed thresholds $k,d$, if $a\le s$ use $U_s(k)$, otherwise use $V_s(d)$. The joint event $K\ge k$ and $D\ge d$ is bounded uniformly by the larger bound. No independence of the counts is needed. The replay checks each row by integer arithmetic with $\pi<22/7$.

**Scope of the numbers.** The table bounds the event at the displayed thresholds. Level 0 suggested the comparison. Before computing the Level 1 counts we reserved the test of getting both bounds below $10^{-6}$ at some split. For a single selection this decision has probability at most $2\cdot10^{-6}$ under the stated model. At the true $a$ at least one of the two bounds would have to fall below the threshold. For either statistic, use the smallest count at which its bound does so and apply its tail inequality. This allows searching over splits. It does not correct for choosing new statistics after inspection. The two selections are dependent and each has its own sampling hypothesis.

**What survives.** Along an observer's path the events can be strongly correlated. Two observers can also lack a record of a real causal connection. Either possibility breaks the inference from missing comparisons to the uniform volume calculation. Other geometries, a separately justified sampling procedure or an independent deterministic calibration remain possible. To infer a duration, check the sampling or interval bounds on the selected events and reserve an independently timed return. Even a maximum time separation between two events need not equal the time along a particular observer's path. No source response or gravity strength follows from order alone.
