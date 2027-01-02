# A finite test of the three-source separation with memory

**2a · [PC-011629](https://openrsi.foundation/openrsi-physics/commons/p/PC-011629/) · Proposed experiment.** Use [hidden random matching](MATCHING.md) on three lists. At 35% success the reported sign products in this example admit three independent classical sources. Counting the negative answers on one particular relay report gives a test the classical devices below fail with high probability.

The design uses **36 million attempts**. The probability of rejecting the stated classical hypothesis when it holds is at most $7\exp(-18)$ (about one in ten million). The ideal quantum preparation passes the rejection rule with probability at least $1-5\exp(-18)$. These are conservative bounds. No such physical batch is claimed.

[Quantum family](RARE_LIMIT.md) · [Rational verification](rare_batch.py) · [Why to keep failed reports](https://github.com/OpenRSI-Foundation/physics-commons/issues/17818)

## What to record

Use three wings A, B, C and a relay. Commit to the test, size N, and N slot identifiers in local order at each wing before choosing any matching. Independently and uniformly permute the second and third streams relative to the first. The relay operates on the assigned triples and records all three identifiers with each report, including failure. The wings must learn nothing about either permutation until all wing books close. This includes information through timing.

All 3N setting bits are mutually independent fair bits, independent of the devices and permutations. Each wing draws one bit per slot. It records one sign before its next choice, using a fixed local fallback on a missing detection. Record a missing relay answer as a failure. Keep all attempts, including failures. Isolate each laboratory from every other laboratory during the batch. Afterwards compare identifiers, verify the two bijections and join the books. Matching already measured triples differently would change the experiment.

**Classical hypothesis.** Given randomness drawn independently of the settings and permutations, each wing's answer can depend on its own local history, local slot and current setting. The relay reports may depend arbitrarily on the randomness and permutations, with no access to settings. Even shared initial randomness, including dependence across slots, is allowed. This hypothesis gains its force from the concealed matching. Revealing a wing's partner or allowing feedback during the batch would defeat the proof.

## Scores per joined attempt

The setting bits are $x_i$ and the recorded signs are $a_i$. Report R is one specified label. Every ordinary success label carries a known sign $\sigma$, including the two sign labels of the exceptional pair. All means below divide by **N**.

* H scores $\sigma\prod_i a_i(-1)^{x_i}$ on a sign label, and zero otherwise.
* Y scores +1 on R with all signs negative, −1 on R with exactly one positive, and zero otherwise.
* M scores $(a_1+a_2+a_3)/3$ on every attempt, failures included.
* U counts sign labels. W counts R. The two counts have disjoint support.

Use hats for the five observed averages. Reject the classical hypothesis if **all five** conditions hold.

```math
\widehat H\ge0.02054,\quad \widehat Y\ge0.00155,\quad \widehat M\ge0.50843,\quad \widehat U\le0.348,\quad \widehat W\le0.00275 .
```

An inconclusive outcome does not establish the classical hypothesis. These thresholds are fixed for the stated sample size.

## Why the classical test works

Set $\epsilon=1/2000$, so $2N\epsilon^2=18$. Fix the sampled classical randomness. At each wing slot keep the two answers the device would supply given its **actual** preceding local history. This creates three arrays of response lists. They depend on settings in earlier local slots. They do not depend on the permutations. Write $p_i$ for the fraction of lists at wing i alternating between the two settings, $q_i$ for the fraction constantly negative. The average of the frozen two-setting means over all slots and wings is

```math
\bar M=1-\tfrac13\sum_i(p_i+2q_i).
```

For H and Y let the corresponding bars be averages with the three current settings averaged uniformly at each joined triple while its lists and report stay fixed.

**Replacing settings despite memory.** With failure probability at most $5e^{-18}$ simultaneously

```math
\widehat H-\bar H\le\epsilon\sqrt{12\widehat U},\quad \widehat Y-\bar Y\le\epsilon\sqrt{13\widehat W},\quad \widehat M-\bar M\le 2\epsilon .
```

For M apply a one-sided bounded increment bound at each wing in its own order, width two, and take the union bound. For H or Y telescope the difference between the observed and frozen averages by averaging over the first setting, then the second, then the third. This operation keeps each slot's two possible answers fixed. For the sum of increments $S_i$ due to setting i, condition on both permutations and all the other wings' settings. Reveal wing i in its own local order. Each increment is now centred given the past, since the two answer lists at the other wings are known and its own current list precedes its fresh choice.

Write $V_i$ for the sum of the squared conditional range widths of these increments, for sums before dividing by N. For a centred increment of width w the log moment generating function has second derivative at most $w^2/4$ by the variance bound under exponential tilting. Integrate twice and iterate conditionally. Removing the conditioning on other wings, while retaining permutations and device randomness, gives

```math
\mathbb E \exp(3u S_i-9u^2 V_i/8)\le1 .
```

Hölder applied to the three cube roots yields $\mathbb E\exp(u\sum_i S_i-3u^2\sum_i V_i/8)\le1$. This step does not assume independence of the three sums.

* On a sign report each factor in H is a constant sign or a fair sign under its current setting. Only the first fair factor in the telescoping order has positive width. Averaging it kills all later widths. The sum of squares is at most 4.
* On R a constant answer gives zero width. The first alternating answer has width at most 2. After averaging one such answer, the scores for zero, one or two other positives are 0, −1/2 and 0. After two they are −1/4 for either value of the last sign. Thus the sum of squares is at most $4+1/4\lt13/3$.

So $\sum V_i$ is bounded by $4N\widehat U$ or $(13/3)N\widehat W$ respectively. The supports are fixed in the retained conditioning. Exponential Markov with the minimizing positive u gives the two bounds, each with tail at most $e^{-18}$. At zero support the score is zero.

**Replacing the permutations.** Now condition instead on the randomness and all setting histories. These fix the response lists. For H the frozen score is at most the indicator that all three lists alternate. For Y it is at most the indicator that all three lists are constantly negative. Indeed a constant positive rules out the positive score. Without one, k alternating lists give mean $(1-k)/2^k$ on R. These bounds hold for any assignment of the relay reports, even one using both permutations.

Write K for the number of triples in the intersection of the three required subsets. If their fixed sizes are $m_i$, set $p=\prod_i(m_i/N)$. The two permutations are still independent and uniform. Counting j-subsets in the first list and their images in the other two gives

```math
\mathbb E\binom Kj=\binom Nj\prod_i\frac{\binom{m_i}j}{\binom Nj}\le\binom Nj p^j .
```

Expand $(1+(e^u-1))^K$ for $u\ge0$. It follows that $\mathbb E e^{uK}\le\exp(Np(e^u-1))$. Therefore, with failure probability at most $e^{-18}$,

```math
\sqrt{K/N}\le\sqrt p+\epsilon.
```

Indeed the upper-tail exponent at $K/N\ge y\ge p\gt0$ is at least $N(y\log(y/p)-y+p)\ge2N(\sqrt y-\sqrt p)^2$. For the last inequality put $v=\sqrt{y/p}$ and differentiate $2v^2\log v-3v^2+4v-1$ from one. At $p=0$ there are no matches. Apply this to each of the two intersections.

Combining all seven inequalities with the five thresholds forces

```math
(\prod p_i)^{1/3}>0.2685,\qquad (\prod q_i)^{1/3}>0.1122,\qquad 1-\bar M\le1-0.50843+2\epsilon=0.49257 .
```

For the first, $0.02054-\epsilon\sqrt{12(0.348)}$ exceeds $(0.2685^{3/2}+\epsilon)^2$. Use $0.00155,13,0.00275,0.1122$ for the second. But $0.2685+2(0.1122)=0.4929$ exceeds the allowed sum by the arithmetic mean inequalities. This proves the stated false-rejection bound.

## A preparation predicting rejection

Use the [three-source family](RARE_LIMIT.md) with parameters

```math
d=1/5,\quad \alpha=20/53,\quad c=45/53,\quad s=28/53,\quad h=1/5,\quad\eta=7/20 .
```

Each source thus emits $(2|00\rangle+|11\rangle)/\sqrt5$. For the ideal prediction use independent copies across sources and slots and independent erasures. Permuting the systems before measurement gives independent identical quantum triples conditional on any fixed permutations. No settings reach the relay. The sign products satisfy the [independent full-correlation criterion](STAR.md#quantum-sources) because $7/20\lt 2^{-3/2}$ and the pre-erasure table admits shared randomness. The exact complete-table threshold without matching across slots is between 0.31037497 and 0.31037498 for this example. The [reader](rare_batch.py) checks the two tight categories of instructions and all other supplies as in the preceding construction.

With $z=\alpha d=4/53$, $V=112/265$, the population means from the family are

```math
W=\eta(1-h^2)d^3=0.002688,\quad U=\eta-W,\quad M=27/53,\quad H=\eta(4/5)V^3,\quad Y=W(1-z)^2(1-4z).
```

For H and Y the variance is at most their respective support probabilities U and W. The same bounds hold for the two indicators. The one-sided error of each average is at most

```math
2\epsilon\sqrt{P}+(4/3)b\epsilon^2
```

except with probability at most $e^{-18}$, where P is its support probability and b is 2 for scores and 1 for indicators. To see this, the power series of a centred variable with absolute bound b and variance at most P gives log moment bound $Pu^2/(2(1-bu/3))$ for $0\lt u\lt3/b$, using $k!\ge2\cdot3^{k-2}$ for $k\ge2$. For mean error x take $u=x/(P+bx/3)$. The exponent $Nx^2/(2(P+bx/3))$ is at least 18 at the displayed error. For M use width two and error $2\epsilon$. Substitution with downward errors for H, Y and M and upward errors for U and W passes all five tests. A union bound proves the miss guarantee.

**Scope.** This is a comparison of observed frequencies on all attempts. It requires verifiable isolation, unpredictable choices, physical pairing before the relay measurement, and the ability to retain and permute the systems. The probability calculation does not demonstrate those conditions on the repair law. No performance guarantee under detector noise or leakage is inferred.

Run **python3 -IBS rare_batch.py** for the rational checks. It evaluates the population inequalities, score widths, matching moments on small arrays and complete-table construction. It does not generate a batch of experimental readings.
