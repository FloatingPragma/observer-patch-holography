# A scalar observable from waiting for one net return

**2a · What D measures.** Use the [two-word registration and clock](README.md), retaining misses. The apparatus is designed around the predicted null condition. D never estimates a position, distance or field amplitude to stop. The trial population is the simulated continuation. The interpretation of a service as time between physical emissions is separate.

[Count generator](waiting.py) · [Stopped records](waiting.json) · [Tests](test_return.py) · [Two surface channels](DEPTH.md)

## First passage

For two settings $i,j$, let $c$ be their randomized return probability. A local disagreement stop has probability $\ell_i=\sqrt{d_i}$ from the [same D detector](../transpose/README.md). Let $q$ be the no-tick probability of a chosen service interval. Use fresh supplies for every question.

1. If a first service has ticks, return zero cost. Otherwise initialize a signed tally at zero.
2. Give eight of ten equally likely choices to a forward comparison. Add one only on a randomized return and no ticks in a fresh service.
3. On one of the other choices subtract one if two independent local clocks both stop by disagreement. On the remaining choice require additionally that two fresh services have no ticks. All other outcomes are waits.
4. Count comparisons until first reaching $+1$. The reading is their count divided by ten, averaged over all initial opportunities, including zeroes. The branch weights were chosen from the return normalization and the two time orientations. The cost counts completed comparisons. Physical controller durations and setup work are outside it.

For a launched walk the mean increment is
$$
 \mu=\tfrac1{10}[8q c-(1+q^2)\ell_i\ell_j]=q(1-Z)/10 .
$$
At positive drift the mean launch duration is $1/\mu$. Indeed the unhit probability at step $m$ is bounded by the probability that the unrestricted tally is nonpositive, exponentially small by Hoeffding. The stopped tally ends at one without overshoot. Wald's identity now gives the mean. At zero drift a finite mean would contradict the same identity. At negative drift there is positive probability of never reaching the target, by the ordinary nearest-neighbour hitting calculation after removing waits. Thus the reading is finite on the spacelike side and equals
$$
 K=q/(10\mu)=1/(1-Z).
$$
This experiment has no finite timelike continuation and does not supply a commutator.

### Finite measurement

Stop every active run by $M=256$. Let $A$ be the indicator of launch. Let $L$ count the executed steps, zero on an unlaunched trial. Let $R$ equal $1-X_M$ on an unfinished launch and zero otherwise. The mean final tally is $\mathbb E(A-R)=\mu\mathbb E L$ by independence of each step from the decision to execute it. Thus $K=\mathbb E A\,\mathbb E L/(10\,\mathbb E(A-R))$ if the denominator is positive. This identity uses finite counts only and the proved continuation of the same step law. The inference would fail for history-dependent drift.

| Pilots | Fair services | From separate return and clock counts | From capped waits with the live deficit | Removing the second backward branch |
|---|---:|---:|---:|---:|
| 0,1 | 0 | 1.21472 | 1.21474 ± .00518 | 1.00702 |
| 0,1 | 1 | 1.35441 | 1.35445 ± .01128 | 1.21477 |
| 0,1 | 2 | 2.26663 | 2.26680 ± .05124 | 2.06777 |
| 1,2 | 1 | .90626 | .90634 ± .00760 | .84396 |

All predictions overlap their count intervals. The last column is disjoint in each case. Merely truncating the third reading without accounting for the remaining tally would have given 1.63043. Identical pilots at zero delay give drift compatible with zero. Pilots 0,2 at two services give drift in $[-.008510,-.008291]$. They supply no finite first-passage scalar.

Use $2^{36}$ grouped independent attempts per case, seed 202612171613. Each step bins live walks by their deficit. The binomial splits integrate the primitive gate outcomes using independently computed native return matrices. The local disagreement probability sums 512 survival terms with $d>.12$, leaving less than $.88^{512}$. No measured return frequency or matrix prediction from the first experiment enters the generation. The two simulations use the same programmes. For $A,L,A-R$ propagate Hoeffding errors of $\sqrt{32/(2N)}+10^{-11}$ times ranges $1,M,M+1$, allowing $2\,10^{-10}$ instead for $A$. The small numerical pads allow for probability rounding. Intervals are sampling bounds conditional on the implemented trials. Each bank uses at most three such comparisons.

## 2b · Identification of the separated kernel

On the de Sitter representation at radius $a$, holding one argument fixed gives $\nabla^2 Z=-Zg/a^2$ and $|\nabla Z|^2=(1-Z^2)/a^2$ by the hyperboloid embedding. Therefore for $Z<1$
$$
 a^2\Box K=(1-Z^2)K''-4Z K'=2K,\qquad
 (\Box-\mathcal R/6)K=0,\qquad \mathcal R=12/a^2 .
$$
At the ordinary four-dimensional free-field normalization $K/(8\pi^2a^2)$ is the spacelike restriction of the [conformally coupled scalar two-point function](https://arxiv.org/pdf/1310.7650#page=6). This follows also by the [flat conformal transformation](DEPTH.md). The overall normalization is supplied. In spacetime dimension $d$ the conformal coupling times scalar curvature is $d(d-2)/(4a^2)$. Substitution of this same $K$ gives $(2+(2-d)Z)/(1-Z)^2$ on the right of $a^2\Box K$. Proportionality to $K$ throughout an open interval requires $d=4$. This distinguishes dimensions for the stated calibrated observable. Other waiting statistics can give other powers.

This establishes a particular two-setting mean and differential equation. It is weaker than the claim that one localized field measured independently at both points has this covariance. The trials combine the two programmes on a fresh copy, and the weight 8 is part of the question. A law for ordered measurements, a positive-frequency condition and higher comparisons require separate evidence.
