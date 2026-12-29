# Can angular measurements locate an unseen launch?

**Yes, in a restricted menu.** On 80 homes, using the individual turns rather than just the last direction of a word identifies all 162 preparations in the [reserved panel](SEARCH.md). The reader gets angular records from 79 homes and knows there is either one negative launch product or none. It cannot infer an unrestricted field. A complement of every launch sign gives identical angular evidence.

[Janus Interval](README.md) is a proposed relative of Janus, the reference law. The final law is open. The reader locates a preparation on a supplied contact chart. Physical range and a persistent object are open.

## 2a · What the readers see

Compare the directions before and after each word. One reader retains their angle. The other sees whether each of the first two turns in the word was straight or oblique. Neither gets the first signs, the launch, the comparison bits or any outcomes from 0. For the second reader the two [question rules](DERIVATION.md) give the following likelihoods.

| Response | Both straight | Straight then oblique | Oblique then straight | Both oblique |
| --- | ---: | ---: | ---: | ---: |
| Long | 1/256 | 15/256 | 15/256 | 225/256 |
| Short | 1/6 | 0 | 5/16 | 25/48 |

For the first reader sum the kernel entries over the four possibilities, same, opposite, acute and obtuse. In either case these probabilities are independent of the starting direction. Conditional on the hypothesis, every response type is fixed by the product equation. The angular innovations are independent under ideal draws.

The [reader](search.py) assigns equal prior weight to all homes and to the empty control. It multiplies the likelihoods for each hypothesis using only the early words and chooses the largest. It abstains for a tie within $10^{-10}$ bits. The preparations run in fixed order but the reader sees one trial at a time without its position. The [receipt](search.json) counts the following outcomes.

| Homes | Early updates | Reader | Correct | Wrong | Tied | Gain in bits at 0 |
| ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 20 | 3 | Endpoints | 17 | 65 | 2 | 0.223 |
| 20 | 3 | Two turns | 77 | 5 | 2 | 2.649 |
| 80 | 7 | Endpoints | 119 | 43 | 0 | 9.183 |
| 80 | 7 | Two turns | 162 | 0 | 0 | 6.295 |

## 2b · A later reading at the excluded observer

Use the full posterior to predict each later endpoint angle at 0, without updating on any later observations. Compare its log probability with that under the prior mixture at the same position. The last column sums this gain across two or four later readings per trial. All four sums are positive. On 80 homes the more accurate locator scores worse on the later observations. The gains are small relative to the number of predictions. They do not establish an ordering of forecast quality.

## Why the larger panel is easier

For each hypothesis form its binary list of short responses in the visible panel. When two lists differ in $d$ positions, let $P,Q$ be their data laws. The chance under $P$ that $Q$ ties or wins is at most

$$
\sum_z\sqrt{P(z)Q(z)}=\rho^d,\qquad
\rho=\sum_i\sqrt{p_i q_i},
$$

where $p,q$ are the long and short rows. Indeed on a tie or loss $P(z)\le\sqrt{P(z)Q(z)}$. Allowing the stated tolerance multiplies the bound by $2^{10^{-10}/2}$. The factorization uses independent innovations. The bound concerns exact likelihoods with this tolerance.

For the two-turn reader $\rho<0.838$. The smallest difference between distinct lists grows from 11 to 108. The [test](test_location.py) sums the bounds over rivals separately for every possible true preparation. On 80 homes the largest sum is below $9.17\times10^{-8}$ per trial. The calculation uses the chart and the preparation menu. It does not estimate this probability by counting successes. Changing the menu or the reader changes the bound.

## How much remains hidden?

Let $x$ be an unrestricted launch in bits. All subsequent angular choices depend on it only through $Lx$, since the initial two columns agree and the field evolves linearly by $L$. Conversely the first response list is $Lx$. The short and long turn laws differ. Hence two launches give identical laws for all these angles exactly when their difference belongs to the kernel of $L$. The ranks are 14 and 68, leaving 6 and 12 invisible bits respectively. The [paired controls](SEARCH.md) reverse every launch product and reproduce every signed direction with the same draws. These are checks on the law. Full books distinguish the launches immediately.

Even identifying just $Lx$ from the endpoints of every word has a cost. With independent fair launch bits, every comparison bit is fair on these two charts, as its row is nonzero. Let $p,q$ now be the four endpoint probabilities and $H$ the entropy in bits. One angle contains

$$
H((p+q)/2)-(H(p)+H(q))/2 < 0.02255
$$

bits about the comparison. The chain rule and subadditivity give at most this much per angle about $Lx$ since the angles are conditionally independent given $Lx$. Copies add no information. For an estimate of $Lx$ with error probability $e$, the conditional uncertainty is at most one bit for whether the estimate failed plus $e$ times the rank for the missed answer. With all 100 or 880 endpoint angles pooled, this forces $e>0.76$ or $e>0.69$ respectively. This bound concerns one free release and the endpoint reader. It leaves the intermediate turns available to a different experiment.
