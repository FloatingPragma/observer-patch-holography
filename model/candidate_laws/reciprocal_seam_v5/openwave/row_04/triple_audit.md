# Independent check of the three-home persistence claim

**OW-04 · Local Partial. Expected ⚠️ on this example.** The
[criterion](https://github.com/openwave-labs/openwave/blob/54a6e47987a948829da9086a06579c59dbdfeb08/MODELS.md#L105)
asks whether the particle state persists in free evolution. The
[three-home experiment](VACANCY.md) demonstrates persistent motion
of a neutral occupancy pattern under the registered repeating release.
The second single gives an extra comparison. Are the two singles
adjacent, or separated by the vacancy? Neither stock is individually
tagged. There is no binding claim.

## Admission and the clocks

The [independent arithmetic](triple_audit.py) uses the 15 matched
origins, enrolled orders and opening loads from the
[bounded extract](vacancy.json), with the same manifest and seven
receiver checks as [the reader](vacancy.py). I checked the supplied
bytes and the [typed replay](test_vacancy.py), without rehashing
the original full arrays. Padding each primary offer with a fair bit
and retaining only the two final double reports gives **192/16384**
for each of the load orders 110 and 101. This reproduces the guard
without internal labels. The two exits both lead to doubles. No
internal link is omitted. The separate zero-change calibration at L
identifies the two neutral singles on these sharp matched launches.
The opening views alone could not establish their neutrality.

L counts one continuing visit per period. At any chosen age use fresh
copies with no intervening position reading. At C the same period
contains two visits. This is a follow-up in the [reconstructed world](../world/README.md).
The shared addresses and histories identify the three sites. The
continuation and its matched records do not come from journal arrival
times.

## A control allowing hidden memory

Let $p_n$ be L's conditional empty frequency. Could an ordinary
stochastic process remember a finite number of alternatives and fake
the whole signal? Allow arbitrary initial probabilities, a fixed
stochastic matrix per period and any fixed terminal response. This
includes periodic schedules with their phase stored in the memory.

* **Thirteen stops.** From the two [native turns](../../SPEC.md#release-and-detection)
  I obtain $H_{ij}=p_{i+j}$, $0\le i,j\le6$, with determinant
  $-2657205/4294967296$. Its inverse has maximum absolute row sum
  $7789/360$. Errors of .0066 per conditional rate still give rank seven,
  since $7(.0066)(7789/360)<1$. A model with $k$ states factors this
  matrix through dimension $k$, ruling out $k\le6$ within that tolerance.
* **All ages.** Some power $h$ of any finite stochastic matrix has
  convergent iterates. Take the common multiple of the periods of
  its recurrent classes, with transient probabilities tending to zero.
  The model thus has a limiting reply along $2hn$. In the
  [even-stop formula](VACANCY.md#why-the-contrast-lasts),
  $2\cos(2\theta)=-1/4$. A sum of a root of unity and its inverse
  cannot be this rational noninteger, so $\theta/π$ is irrational.
  Along the same subsequence the cosine is dense in $[-1,1]$.
  The quadratic ranges from zero to $361/756$ at $-7/12$.
  The limiting superior absolute error is at least **361/1512**.

The second statement is a theorem about the exact predicted sequence.
An unrestricted finite memory can replay any finite table. An external
counter choosing a new rule at each age falls outside the comparison.

## A conserved reading from eight ordinary stops

A fresh lottery of stops $n$ through $n+7$ with weights
$(16,12,16,19,19,16,12,16)/126$ gives the same L frequency **20/63**
at every age. Its polynomial is proportional to
$(1+z)(4z^4+z^2+4)(4z^2-z+4)$. It vanishes on all ratios of distinct
period eigenvalues. It thus returns exactly the long-time mean of
any effect. The other end has the same mean. In the lottery, exactly
one end is empty when the two singles are adjacent, giving adjacency
**40/63** and separation **23/63**.

There is also a link to the [exchange action](../action/README.md#which-links-count-during-a-wait).
Let $P,Q$ project on the odd combinations at L–C and C–R, and
$A=I-(1+i)P$ be the first turn. In units $π/2$, the sum of generator
expectations in one period is given by $G=P+A^* Q A$. Write bars for
the lottery, $D$ for the empty-at-L indicator and $J$ for the projector
on the uniform vacancy amplitude. Exact matrix multiplication gives

$$
 \bar G+3\bar D+J=2I.
$$

Every sharp mixture of the three placements has $\langle J\rangle=1/3$,
preserved by both turns. Thus on the guarded ensemble the mean
exchange contribution is $(π/2)(5/3-3·20/63)=5π/14$ radians per
period. An error $e$ per L frequency costs at most $3πe/2$ in this
prediction. The exchange convention fixes the phase zero. This is
neither an absolute rest energy nor evidence for an attractive force.
An arbitrary coherent input need not have the stated uniform weight.

## Review consequence

The [standing review](https://github.com/openwave-labs/openwave/pull/749#pullrequestreview-6060088147)
and [close-out](https://github.com/openwave-labs/openwave/pull/754)
ask what fixed the pieces on which persistence depends. Here the
exterior reports occur in the run and the model supplies both turns.
This removes a freely chosen internal cut. The triple was selected
retrospectively, the release excludes doubles, and the follow-up
supplies the repeating schedule with fixed exterior. Changing how
the readout is copied can destroy the sustained contrast. The
single example lacks an independent selection record for the
decisive preparation. A transfer to an independently motivated
cohort retaining failed opportunities would test this limitation.

From RER run
`python -B -W error -m model.candidate_laws.reciprocal_seam_v5.openwave.row_04.triple_audit`.
