# Can the old private comparisons produce the new conditional replies?

**Yes, after a report has arrived.** All twelve [conditional response vectors](STEERING.md) can be used without storing a real vector or adding a new source of probability. For a single subsequent sharp question, thirteen ordinary private sign products always suffice. Twelve cannot cover the whole table under the access restrictions below.

[Rule](sign_channel.py) · [Exact checks](test_sign_channel.py) · [The missing joint reading](JOINT_STEP.md)

Experimental Janus Balance. Janus is the reference candidate and the final law is unknown. This is a calculation for a proposed change of the local response in OPH-04 and OPH-05. It adds no sphere readings.

## 1 · What is available

A home has received one axis and one sign from the other home. Fix the positive orientation, using reflection for the other. The twelve possible reports can be stored in twelve labels. The receiving home now gets its own question. Allow fresh independent calls to the [Janus sharp comparison](../janus/law.py) on native ports. Each supplies its sign product. The private pole and any finer information about the random ticket stay inaccessible. Fair choices with rational probabilities are free. The incoming report identifies the conditional question. The rule has no other private memory correlated with that report.

This is a change of the use of a label. A mixture of the earlier signed resets cannot give eight of the twelve conditional vectors. Conversely, since the twelve vectors are distinct unit vectors, any exact representation by mixtures of response labels that individually obey the same unit bound requires at least twelve labels. A unit vector cannot be a nontrivial average of different points in the closed unit ball. These two costs concern the interface for one reply. There is no claim of minimum storage for the machine doing the arithmetic.

## 2a · Minimum worst-case count

Let $g=1/\sqrt5$ and $p=(1+g)/2$. Every sharp product is constant, a coin of bias $p$, or its opposite. This follows by the [native sign calculation](DERIVATION.md). Thus even adaptive use of at most $n$ such products reduces to a function of $n$ independent coins and rational choices. Pad with unused coins if needed. Average the acceptance probabilities over permutations of the $n$ coins. This loses nothing because all words with the same number of positives have equal weight.

The target for question $a$ after report $(b,j)$ is $(1+V_{bj}(a))/2=A+B\sqrt5$. Both coefficients are rational by the [directed reconstruction](steering_prediction.py). Write

$$
\binom nk p^k(1-p)^{n-k}=a_k+b_k\sqrt5 .
$$

A rule accepting with probability $r_k$ at count $k$ must solve $\sum a_k r_k=A$ and $\sum b_k r_k=B$, with $0\le r_k\le1$. The conjugate experiment interchanges $p$ and $1-p$, so $a_k>0$ and $b_k/a_k$ increases with $k$ by the increasing ratio of the two binomial probabilities. At fixed $A$ fill the largest counts first, using a fractional last count if needed. Moving any available mass from a lower ratio to a higher one increases the second sum. Thus the rule gives the largest possible second coefficient. Reversing the counts changes its sign. Interpolating with the constant rule $r_k=A$ realizes every intermediate coefficient with rational choices. The [compiler](sign_channel.py) checks budgets in increasing order.

| Smallest budget | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 9 | 13 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Question and report pairs | 8 | 45 | 8 | 1 | 1 | 2 | 2 | 2 | 1 | 2 |

An independent lower bound uses question 1 after the negative reply on 11. Its required mean is $2g$. Conjugating every probability would change its mean to $-2g$. The difference in the two positive-answer probabilities is $2g\approx .89443$. Any rational rule has the same conditional behaviour on a fixed coin word in both experiments. The difference therefore cannot exceed the total variation distance of the two input distributions. By direct recursion this is .89114 with twelve signs and .91758 with thirteen. The [checks](test_sign_channel.py) compare the exact numbers and verify all 72 compiled distributions.

## 2b · What this still costs

The home must know the other setting and reply before its own decision for this rule. That report belongs in its history. A local choice between two pre-existing signs, independent of any later input, cannot supply the same complete table. The [local content bound](JOINT_STEP.md) still applies. Extending this response to several successive probes, preserving a relation during the update and obtaining independent clock readings on a settled sphere remain open.

~~~sh
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/test_sign_channel.py
~~~
