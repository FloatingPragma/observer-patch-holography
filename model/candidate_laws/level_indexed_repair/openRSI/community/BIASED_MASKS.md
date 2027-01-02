# Two relay reports suffice for the biased three-wing example

**2a · Conditional theorem for [PC-011629](https://openrsi.foundation/openrsi-physics/commons/p/PC-011629/).** Consider [complete tables](POSITIVE.md) admitting shared randomness before erasure, with independent outer answers whenever the relay is ignored. For three wings the largest success rate guaranteed for independent classical simulation is the same with **two** possible reports before erasure as with arbitrary finite reports. It is

```math
\frac{7-3\sqrt5}{2}=0.145898\ldots .
```

The [three-wing theorem](SHARP_THREE.md) proves the lower guarantee. Here we prove sharpness with an exact threshold for each member of a family approaching the displayed limit. Independent quantum sources allowed to select reports and failures face exactly the same threshold on these targets. In particular, they cannot produce these tables before erasure. The upper limit therefore leaves open the guarantee for targets that themselves have an independent quantum preparation.

[Exact probability checks](biased_masks.py) · [Fair examples](FOUR_MASKS.md)

## What the laboratories record

Match attempts by identifier before selection. Three wings choose independent setting bits x, independently of the sources, and each records a bit. The relay has no setting. It reports **star** or **circle**. Retain the report with independent probability $\eta$ and otherwise replace it by a third label, failure. Keep all answers on every attempt. A competing simulator may adapt its sources to the table and let the relay select any of the three labels using everything it receives.

Use the [mask convention](FOUR_MASKS.md#a-shared-table-of-permutations), first wing at the least significant bit. A pair of three-bit words $(a,f)$ specifies three lists, one answer per setting on each wing. The answer word is $a\oplus(x\land f)$ with bitwise exclusive OR and AND. For $0\lt p\le1/4$ choose the pair by shared randomness.

* Give each of $(0,0),(2,0),(4,0),(6,0)$ probability $(1-2p)/4$.
* For each a from 0 to 7 give $(a,f_a)$ probability $p/4$, with masks in that order

~~~text
3  7  6  6  3  5  7  5
~~~

Report star on exactly the following four pairs, and circle on all others.

```math
G=((0,0),(4,3),(3,6),(7,5)).
```

The first branch gives a zero at wing one and independent fair answers elsewhere. For each setting the second branch permutes all eight answers, by [direct check](biased_masks.py). Thus the unfiltered answers are independent, with one probabilities $p,1/2,1/2$ at either setting.

## What the star cells force

The four columns below specify the star answers. At each displayed setting the probabilities of these answers **together with star** are $\eta(1-2p)/4,\eta p/4,\eta p/4,\eta p/4$ in order. All other answers with star have probability zero.

| Setting word x | $(0,0)$ | $(4,3)$ | $(3,6)$ | $(7,5)$ |
|---:|---:|---:|---:|---:|
| 0 | 0 | 4 | 3 | 7 |
| 1 | 0 | 5 | 3 | 6 |
| 2 | 0 | 6 | 1 | 7 |
| 5 | 0 | 5 | 7 | 2 |

In each of $0\to1$, $0\to2$ and $1\to5$, a single wing changes setting. The two unchanged wings distinguish all four columns. For example, in $1\to5$ the two low bits remain 0, 1, 3, 2 respectively.

For a classical model sample every local coin in advance. A tuple of lists producing a star belongs to a definite column at setting 0. It must stay in that column at 1 and 2, and hence at 5. Otherwise some setting would have a forbidden answer with positive probability. These rows test both settings at every wing, so only G can contribute, each with its displayed mass. This uses the conditional laws across settings. No attempt measures both local answers.

## Why a quantum simulator faces the same product bounds

Assume $\eta\gt 0$. We prove that each required star mass is at most the product of three local list probabilities under some independent priors matching the measured unfiltered marginals. In a classical simulation this follows from the independent sources and the preceding paragraph.

For an independent quantum simulation let $\rho_i$ be the unfiltered state of wing i. Each source supplies just its wing and the relay. Local private coins can be absorbed into the measurements. The subnormalized joint outer state $\sigma$ for star satisfies

```math
0\le\sigma\le\bigotimes_i \rho_i,
```

since summing over all three relay labels gives the product on the right. Fix a wing and use its setting change in the table. On star, condition on each answer pair of the two unchanged wings. These four subnormalized local states sum to that wing's marginal of $\sigma$. Each state gives a definite answer for **each** local setting, since the remote answers identify a column in both rows and the same state is tested in both cases.

For a positive effect $0\le E\le I$, a state giving it probability zero or one is supported on the corresponding eigenspace. This follows by taking the trace against E or $I-E$. Hence the supports for different local lists are orthogonal. For each list take the projection onto the span of the supports giving that list, grouping equal lists if necessary. Both setting effects for answer one act by the prescribed bits there and preserve the orthogonal complement.

The tensor product of the local support sums supports $\sigma$, since each local complement has zero probability on it. Measuring the local list projections on $\sigma$ therefore gives a distribution of total mass $\operatorname{tr}\sigma$ reproducing all star cells by reading the requested list bits. The preceding column argument forces its tuple masses. Measuring the same projections on $\bigotimes_i\rho_i$ bounds each of those masses by a product of local probabilities.

At a wing any remaining probability of $\rho_i$ on the complement can be assigned to the four lists by coupling the two residual answer distributions, for example independently after normalization. The effects are block diagonal, so this completes a local prior with both measured marginals and can only increase the product capacities. This argument needs no commutation of the two measurements outside the star supports.

## The exact threshold

Put $c=p/(1-2p)$ and let r solve

```math
(1-r)^2=(1+cr)r,\qquad 1/3<r<1/2 .
```

The sides have opposite monotonicity. Their difference is positive at $1/3$ and negative at $1/2$ since $0\lt c\le1/2$. For both kinds of independent simulation the largest success probability is

```math
\eta_{\ast}=r(1-r)^2.
```

**Upper bound.** At wing one the probabilities of lists $11,01,10,00$ are $pu,p(1-u),p(1-u),1-2p+pu$ for some $u\in[0,1]$. On wings two and three each constant list has probability $v/2,w/2$ respectively and each changing list $(1-v)/2,(1-w)/2$. The required star tuples $(3,6),(7,5),(4,3),(0,0)$ give in order

```math
\eta\le\min\lbrace u(1-v)(1-w),\ (1-u)v(1-w),\ (1-u)(1-v)w,\ (1+cu)vw\rbrace .
```

Write $s=\sqrt{vw}$. By arithmetic-geometric mean, $(1-v)(1-w)\le(1-s)^2$. Also $\min(v,w)-vw\le s(1-s)$. Thus

```math
\eta\le\min\lbrace u(1-s)^2,\ (1-u)s(1-s),\ (1+cu)s^2\rbrace .
```

For $s\ge r$ the first two terms bound $\eta$ by $s(1-s)^2$ by considering $u\le s$ and $u\ge s$ separately. This function decreases for $s\ge1/3$. For $s\lt r$ and $u\le r$ use the third term and the defining equation. If $s\lt r$ and $u\gt r$, the second term is below $(1-r)r(1-r)$ since $s(1-s)$ increases up to $1/2$.

**Attainment.** Take $u=v=w=r$. The four first-branch tuples each have product mass $(1+cr)r^2$ times their target mass. On the other eight tuples the first wing has prior mass at least $pr$ for a constant list and exactly $p(1-r)$ for a changing one. Every mask there flips either two or three bits. The available product mass is therefore at least $r(1-r)^2$ times the target mass.

At each tuple select its prescribed binary report with probability $\eta_{\ast}$ times its target mass divided by its product mass. Otherwise give failure, including always on tuples outside the table. This reproduces both successful labels. Subtraction from the unfiltered product gives every required failure cell. Independent quantum sources can implement the same model by sending copies of orthogonal classical registers. Further erasure gives every lower rate.

As $p\downarrow0$, $r\to(3-\sqrt5)/2$, yielding the displayed upper limit. At zero the second branch disappears. The remaining target has an independent classical explanation before erasure, since the unfiltered answers can be constant lists and the relay can recognize $(0,0)$.

[The fair examples](FOUR_MASKS.md) also need only a binary report. With just one label before erasure there would be only the product answers and an independent failure coin, always simulable at success one.

Run **python3 -IBS biased_masks.py**. The [replay](biased_masks.py) checks the unchanged answers, enumerates every possible list tuple against the zero cells and tests both reports and all failures at four rational biased examples and the fair examples through six wings. The argument for additional wings uses the copied bit. These are conditional probability statements. No physical implementation or finite-sample guarantee is assumed.
