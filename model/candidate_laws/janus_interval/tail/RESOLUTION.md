# Can one autonomous jump clock account for the recorded turns?

**The endpoints allow it. Keeping the intervening turn rules it out in the finite class below.** One extra binary condition per direction suffices for a single question. Reusing this particular instrument requires an intervention between questions. It gives an explicit apparatus alternative to reading the angular scale as proper time.

This is a calculation on the [two-turn reader](README.md) for a contact variant of Janus Interval. Janus is the reference candidate and the final law is open. The [clock premise](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1708-L1745) calls for specifying the instrument and comparing its readings. The following test concerns finite classical jump models and two successive observations. It makes no exclusion of unitary evolution, quantum instruments or clocks in general.

## 2a · What the observer measures

From the signed direction $p$ at the start of a word read $m$ after its first comparison and $r$ after its second. The last comparison always keeps $r$. With probability $s$ the first comparison is straight, in which case $m=p$. Otherwise all ten oblique directions are possible. The opposite $-p$ is impossible. From an oblique $m$, a second oblique choice can reach $-p$.

The [exact enumeration](test_resolution.py) starts from native service responses. The [endpoint calculation](../DERIVATION.md) gives $H$ and $F=H^2$. Both belong to the same continuous family of transition matrices. Here are the predictions conditional on any starting direction, using ideal fresh draws.

| Setting | First straight | Both straight | Opposite after one | Opposite after two |
| --- | ---: | ---: | ---: | ---: |
| Short | 1/6 | 1/6 | 0 | 1/24 |
| Long | 1/16 | 1/256 | 0 | 9/128 |

A retrospective split of the [same 4,608 terminal readings](angular.json) gave zero direct opposites on either comparison. After two comparisons 99 of 2,316 short words and 155 of 2,292 long words reached the opposite. Both turns were straight in 390 and 14 words respectively. This is an audit of the earlier sample. The zeros in the table are proved from the rule. Finite counts alone cannot distinguish zero from an arbitrarily small probability.

## 1 · What is impossible even with unobserved conditions?

Consider one finite continuous-time Markov chain with a constant generator of finite rates. The observation is a fixed map from its conditions to the twelve directions. Allow any initial distribution over conditions reporting $p$. Read twice, passively, at positive fixed elapsed times with no reset. The support at any positive time is exactly the set reachable from the initial support by positive-rate transitions. Every finite path of this kind can run within any positive interval and then stay at its destination with positive probability. Every actual transition follows such a path.

A positive probability of $-p$ after two comparisons therefore implies a positive probability after one. This contradicts the table for each setting. The proof survives independent random observation times that are positive and finite. It does not cover a reader that stops upon a particular event.

**Even a changing generator on the twelve directions faces a bound.** Take fixed initial and final times, a common integrable rate schedule independent of the starting direction, and a passive intermediate reading. Let $K$ be the final transition matrix and $\lambda_i(t)$ the exit rate at $i$. The forward matrix equation gives

$$
\det K=\exp\left(-\int\sum_i\lambda_i(t)\,dt\right)
=\prod_i\Pr_i(\text{no jump})
\ \le\ \prod_i\Pr_i(m=r=i).
$$

Indeed the logarithmic derivative of the determinant is the trace of the generator, and a path with no jump gives two unchanged readings. The [spectrum](../DERIVATION.md) gives $\det H=2^{-30}$ and $\det F=2^{-60}$. Yet $(1/6)^{12}<2^{-30}$ and $(1/256)^{12}<2^{-60}$. This second argument concerns the twelve visible directions only. Neither argument treats a measurement that changes the dynamics as a passive reading.

## An exact single-question construction

Under the constant-generator assumptions above, require a single question with the same instrument for all starting directions. Every visible direction $q$ needs at least two conditions. If $q$ has just one, start at an oblique $p$. Its preparation reaches that unique condition. The preparation at $q$ must then be able to reach $-p$, also oblique to $q$. Concatenation makes $-p$ reachable from $p$, which is forbidden. Hence at least 24 conditions are necessary for the first question.

They suffice. Each direction has a ready and a spent condition. Start ready. At unit rate jump once to a spent direction according to the native oblique kernel $O$. Spent conditions never jump. In ready then spent order the generator is

$$
Q=\begin{pmatrix}-I&O\\0&0\end{pmatrix},\qquad Q^2=-Q .
$$

At the supplied duration $-\log s$ the transition matrix is $I+(1-s)Q$. Ignoring the flag gives exactly $sI+(1-s)O$. Reset the flag at the observed direction for a second question. Use $s=1/16$ for each long comparison. In the short setting use $1/6$ first, then $1$ on a stay and $3/8$ on a change. This reproduces the joint angular readings, with the reset and durations explicitly supplied. It makes no prediction of the individual pole signs.

A precise next test is whether the observer's own record mechanism supplies the intervention and fixes its duration independently. Treating the first turn as an internal event instead of an independent clock reading also survives. No common proper duration, modular generator or stress calibration follows from the endpoint identity alone.
