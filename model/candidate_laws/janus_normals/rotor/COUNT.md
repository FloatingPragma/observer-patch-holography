# Can a reader count the turns it did not see?

**Janus Normals · nearest orientation · 1, 2a and 2b.** Three steps cannot be identified from their endpoints even with unlimited releases. One intermediate direction changes the answer. On 80 homes the readings then require a one-step interval followed by a two-step interval on at least 96.7 percent of paths in the tested class. A step here is an orientation comparison. An idle wait can still escape detection. The final law remains open.

[Plan](COUNT_PLAN.md) · [Rule](nearest.py) · [Reader](count.py) · [Records](count.jsonl) · [Checks](test_relay.py)

## Remove the switches

**1 · Substrate.** Keep the [relay contacts and order](RELAY.md) and open each whole sphere with the ordinary [Janus Normals preparation](../law.py). The first tags are unrestricted. Remove the relay switch and the extra random signs at direct returns. Every time an answer or request must select one end of the next question line, choose the nearer end. The line itself is still a supplied independent uniform choice.

Follow the contact from 8 to 11, back to 8, then to 0. Start with the signed first answer $v$ at 8. Orient the three requests $A,B,Q$ successively toward the preceding direction. On a direct link orient $Q$ toward $v$ immediately. At 0 compare the nearer end of the incoming axis to $Q$ against the second question. Keep the final turn about the local reference oriented toward $v$. Neither first tag selects a branch. Without a return keep the local service. This changes comparison choices while preserving the previous dependencies and pulse count. It makes no claim that the chosen directions or private probes are forced by the OPH axioms.

The [reader](count.py) uses one settled book at a time. Home 8 has its own first answer and can compare all three requests directly. Homes 0 and 11 can check them after collection, as can the highest address. Freeze the same triples found in the direct [receipt chart](RELAY.md#recover-the-path-from-the-book). The middle request $B$ stays hidden for the count. Reveal it only for a separate final comparison.

## Why the endpoints cannot tell

**2a · Measurement.** For twelve oriented directions, put $T_{xy}=1/6$ when $x\cdot y>0$ and zero otherwise. The six allowed directions consist of the input and its five acute neighbours. Let $J$ have all entries $1/12$. The sign matrix $S=12(T-J)$ has zero row and column sums. For the six pairs of opposite ports, an even input other than the constant part is lost in one step. On the odd part the integer identity
$S^2=4S+16I$ holds. One way to check it on the full chart is to replace $I$ there by the odd projection $(I-P)/2$, where $P$ interchanges antipodes. The entries of $S^2$ are 12 on the diagonal, −12 opposite and $4S_{xy}$ otherwise.

It follows that $T^2=T/3+I/9$ on the odd part. Applying this relation twice, and checking the constant and even parts, gives

$$
 T^3=\frac{T+2T^2+9T^4}{12}.
$$

The [integer check](test_relay.py) compares every matrix entry. Thus a source that instead uses one step with probability $1/12$, two with $2/12$ and four with $9/12$ gives exactly the same endpoint law at every input. It never uses three. Even the mean count changes from 3 to $41/12$. The equality concerns the two published endpoints. It need not survive disclosing intermediate directions.

## What one more mark establishes

Suppose an interval consists of a nonnegative integer number $N$ of these comparisons, with fresh independent uniform lines. Permit the count distribution to vary between paths. It must be independent of the fresh draws within the interval. Require the sampling independence in the [plan](COUNT_PLAN.md). The response at fixed count is $T^N$. These are restrictions on alternative descriptions. A direct table with arbitrary memory can reproduce the observations too.

For one fixed input, group the output directions as equal, positive oblique, negative oblique and opposite. Counting gives

| Steps | Equal | Positive oblique | Negative oblique | Opposite |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 1 | 0 | 0 | 0 |
| 1 | 1/6 | 5/6 | 0 | 0 |
| 2 | 1/6 | 5/9 | 5/18 | 0 |
| 3 | 13/108 | 55/108 | 35/108 | 5/108 |

For $n\ge1$ the table row obeys the same recursion as the matrix,

$$
 T^{n+2}=T^{n+1}/3+T^n/9+5J/9 .
$$

Consequently every count at least two has probability at least $5/18$ of a negative dot product. Every count at least three has probability at least $5/108$ of the exact opposite, since every entry of $T^3$ is at least that large and subsequent steps average its rows. The probability of a negative oblique reading is at most $1/2$ at every count by the table and recursion.

* From $v$ to $A$, let $e_n$ be the probability of an equal direction and $f_n$ the probability of either negative outcome at count $n$. The score $1-e_n-3f_n$ is zero at counts zero and two and $5/6$ at count one. For $n\ge3$ the recursion gives $f_n\ge f_{n-1}/3+5/18\ge10/27$, so the score is negative. Average over counts. With upper bounds $U_{\rm same}$ and $U_{-}$ on the respective observed probabilities, this gives $\Pr(N=1)\ge(6/5)(1-U_{\rm same}-3U_{-})$.
* From $A$ to $Q$, let $L$ bound the negative oblique probability from below and $U$ bound the opposite probability from above. Then $\Pr(N\ge3)\le108U/5$. Only two steps can contribute a negative oblique result without also allowing the exact opposite. Thus $\Pr(N=2)\ge(18/5)(L-\tfrac12\Pr(N\ge3))$.

Here probabilities can be averages over the tested paths. In the zero-error limit, the two predicted rows force one and two steps respectively. For finite samples combine the lower bounds by subtracting one from their sum. No independence between the two intervals is needed. This counts steps on a common path only when the two intervals concatenate.

## What was recorded

**2b · Shared history.** The 1024 releases starting at 52600000 on 20 homes have 10219 positive first tags out of 20480. The 4096 starting at 52700000 on 80 homes have 164032 out of 327680. No release is filtered by the tags. On the two sizes, the incoming axis matched the receiver's second question 519 and 13570 times. Every signed answer agreed with the prediction from $v,Q$.

| Homes | Marks compared | Equal | Positive oblique | Negative oblique | Opposite |
| ---: | --- | ---: | ---: | ---: | ---: |
| 20 | $v,A$ | 516 | 2556 | 0 | 0 |
| 20 | $A,Q$ | 494 | 1736 | 842 | 0 |
| 20 | $v,Q$ | 373 | 1527 | 1017 | 155 |
| 80 | $v,A$ | 13574 | 68346 | 0 | 0 |
| 80 | $A,Q$ | 13918 | 45201 | 22801 | 0 |
| 80 | $v,Q$ | 9661 | 41782 | 26669 | 3808 |

All 24 intervals cover their predictions. Each path uses a distinct initial answer, two distinct third question lines and a distinct middle line. Even at a shared home these draws occupy different slots. The 3072 and 81920 paths therefore give independent samples for each group under the stated preparation. There are no negative final steps from $B$ to $Q$ when unmasked.

For each ordinary frequency the [planned](COUNT_PLAN.md) error is $\sqrt{\log(1200)/(2n)}$. For each of six specified rare events with zero appearances use $1-1200^{-1/n}$ as upper bound. This remains valid with independent unequal probabilities since the product of the miss probabilities is at most the $n$th power of their mean. The combined error probability is at most $54/1200$.

| Homes | Lower bound for one | Lower bound for two | Both |
| ---: | ---: | ---: | ---: |
| 20 | 0.949 | 0.774 | 0.724 |
| 80 | 0.992 | 0.974 | 0.967 |

The result excludes the endpoint mixture as an account of both intervals within this class, including on the smaller sphere. The marks are directions on agreed pages. Neither the number of unrecorded waits nor a duration per comparison follows. Interpreting this as physical proper time would require an independent instrument that changes during those waits.

## How much memory is needed?

Consider a longer sequence of $n>0$ comparisons with independent uniform lines. Keep the two endpoint directions and selected intermediate directions in order. Fix the locations in the design before the draws. Only the directions are released, with no count labels. Test the design against replacing any interval by an independent mixture of counts, with the same transition rule.

In this class the **minimum number of intermediate directions** needed to identify the exact total from the ideal joint law is $\lceil n/2\rceil-1$.

* Retain a direction after every second comparison, omitting a redundant final mark. Every interval then has length one or two. The two support tests above force the intended count on each interval with probability one.
* With fewer marks at least one gap has length $k\ge3$. Multiply the endpoint identity by $T^{k-3}$. Replace this gap with $k-2,k-1,k+1$ steps in proportions $1,2,9$. This preserves the transition between its marks for every input. Composition preserves the full joint distribution of the retained directions, even though no replacement history has the intended total.

This bound counts complete intermediate directions. It does not cover adaptive sampling, a separate counter or other encodings. In particular it says nothing about a minimum number of bits for an arbitrary memory law.

## What if all extra trips are returns?

Here is an alternative to storing intermediate directions. It requires a check of **parity**. On a given interval suppose every candidate count is $N=d+2K$, with $d$ fixed at zero or one and $K$ a nonnegative integer. One way to realize that assumption is to require all extra trips to contain two independent nearest comparisons. A mere exchange of two messages need not meet it.

Score an endpoint pair by its dot product $g_+$ and also by $g_-$, which reverses the sign on the oblique pairs alone. For every fixed starting port the two conditional means after $N$ steps are

$$
 \mathbb E[g_\pm\mid N]=\lambda_\pm^N,\qquad
 \lambda_\pm=(1\pm\sqrt5)/6.
$$

At zero steps both scores are one. At one step average the five oblique neighbours and the one repeat. The matrix recursion gives the remaining powers since each score has zero uniform mean.

Divide the two measured means by $\lambda_\pm^d$. They are then $\mathbb E X$ and $\mathbb E X^\gamma$, where $X=(\lambda_+^2)^K$ and $\gamma=\log(\lambda_-^2)/\log(\lambda_+^2)>1$. Equality with the pair predicted by a fixed count forces $X$ constant by strict convexity. Thus **any** fixed count of known parity is identifiable from ideal endpoint distributions alone. The markers become hard to distinguish at long intervals because both powers decay. The book here has no independent parity detector.

## How much wrong parity would hide three steps?

Let $p_3$ be the fraction of three-step paths and $e$ the fraction with an even number of steps, including zero. For exact three-step endpoint statistics,

$$
 p_3+\frac{42}{11}e\ge1 .
$$

This is sharp. In the four outcome bins above, use scores $(79,-5,247,-1289)$. The mean under a uniform output is zero. At counts zero through five the means are $79,9,79,82/3,161/9,9$. The same recursion keeps every later mean between zero and nine. Hence the mean $M$ satisfies

$$
 M\le 9+\tfrac{55}{3}p_3+70e .
$$

Substitute $M=82/3$ for the bound. The [matrix check](test_relay.py) gives the attaining mixture

$$
 42T^3=4T+11T^2+27T^5 .
$$

Thus with no three-step paths the smallest possible even fraction is $11/42$. Mixing this example with the intended three steps attains the line up to that fraction.

The score was derived after the runs. Reuse the simultaneous four-bin frequency intervals without introducing another test. With common error $\delta$, the lower endpoint for $M$ is at least the sample mean minus $1620\delta$, the sum of absolute weights times the error. The 80-home data give $p_3+(42/11)e>0.414$. The smaller sample gives no positive bound. This illustrates both the cost of discarding $A$ and the need to identify the parity independently before using the two decays as a clock.

## Replay

The [temporary variant](nearest.py) uses the [pinned Collider](../RESULTS.md#replay) and the separate Python settlement. The [records](count.jsonl) include the complete panel digest, positive first tags, the three rows in table order, negative final steps and each triple with its on-axis count and errors.

~~~sh
set -o pipefail
m=model.candidate_laws.janus_normals.rotor
d=model/candidate_laws/janus_normals/rotor
python -B -m "$m.count" "$OPH_REPLAY_KERNEL" | diff "$d/count.jsonl" -
python -B -m "$m.count"
python -B -m pytest -q -W error --confcutdir="$d" "$d/test_relay.py"
~~~
