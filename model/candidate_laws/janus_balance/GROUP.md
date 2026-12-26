# Can a home forget just one distinction?

A home says which pair contains the answer. Does it also privately choose a member? At 80 homes the next reply distinguishes these two operations. The detector that keeps both alternatives exceeds a bound for **every mixture** of the earlier sixty turns and fresh product pairs. At 20 homes the same statistical test leaves a tie.

[Plan](GROUP_PLAN.md) · [Repair](group.py) · [Path calculation](group_paths.py) · [Peer readings](group_trial.py) · [Receipts](group.json) · [Tests](test_group.py)

A [second implementation](SIX.md) recovers the same replies from six calibrated tables and an equivalence for an ignored answer.

This is an experimental Janus Balance service. Janus is the reference candidate and the final law is open. The question concerns OPH-03 on two local detectors with grouped answers.

## 1 · Substrate

Use frames $F=0$ and $G=3$ of the [retained turn](RELATION.md). Both offer four fine labels. Open with the three private signs in $F$. Rename the opening tag 1 by common right multiplication of the two frames by a member of the four-turn subgroup. This permutes the four indices by exclusive or with the opening tag combined with 1. The relative transition weights are unchanged. Keep every opening. The home uses the actual indices for storage and the corresponding shifted subsets for the two groups.

In $F$ let $P$ mean indices 0 or 1. In $G$ let $Q$ mean 0 or 2. At a grouped question the peer receives just one bit, with a mask independent of the alternative. The request names the frame and distinguishes grouped from fine. Both ends know the local protocol. The fine answer ends this experiment and supplies the next ordinary signed direction on longer books. There are no extra contacts. All choices finish by local count five. These counts give no physical clock.

### Which rule is forced within this design?

Give each label one signed real register. Assume a reversible linear change of frame that preserves total load on **every** real input. A register $x$ contributes $f(x)$, even, nondecreasing in $|x|$, with $f(0)=0$ and $f(1)=1$. Add the loads and use their fractions as reply probabilities. This specifies an apparatus class. The finite books do not imply these assumptions.

The earlier table has three possible destinations in each column. Thus some row of the invertible change $U$ has nonzero entries $a,b$ in different columns. Take finite differences along those two input coordinates of

$$
\sum_i f((Ux)_i)=\sum_j f(x_j).
$$

The mixed difference on the right vanishes. On the left each summand depends only on one coordinate of $Ux$. Those coordinates vary independently. Thus $\Delta_{ah}\Delta_{bk} f(t)$ is constant in $t$ for every $h,k$. Choose opposite increments. Evenness and evaluation at zero give

$$
f(t+y)+f(t-y)=2f(t)+2f(y).
$$

Induction gives $f(nt)=n^2f(t)$, hence $f(t)=t^2$ on the rationals. Monotonicity extends it to all reals. The frame change must be orthogonal. This derivation would fail for a finite input list alone.

The magnitudes now follow from the calibrated transition probabilities between fine labels. Write $a=(\sqrt5-1)/4$, $b=(\sqrt5+1)/4$ and $h=1/2$. The [path reader](group_paths.py) starts from relative permutations. It makes seven entries positive along a spanning tree of the row and column graph by changing the signs of coordinates. Of the 32 sign choices left, exactly one preserves the load.

$$
U=\begin{pmatrix}
a&b&h&0\\ b&-a&0&h\\ h&0&-a&-b\\ 0&h&-b&a
\end{pmatrix},\qquad U^t=U=U^{-1}.
$$

Sign conventions cancel in every sequence since a coordinate sign change commutes with the group selector. On receiving an answer keep the supported vector nearest the old one in squared load. Dropping precisely the rejected entries is the unique minimizer, by the sum of squared coordinate differences. This least change requirement is a further choice. The alternative rule privately samples a fine label and remembers that label alone. Both have the same probabilities for an isolated grouped question on a fine input.

The implementation starts on unit vectors and keeps unnormalized entries in the field of rational combinations of one and $\sqrt5$. It uses exact ticket cuts. Four registers suffice for these books. The number of digits per register matters for longer histories.

## 2a · Observer measurements and effective fields

For a mixture of normalized real columns $x$, let $D$ be the average of $xx^t$. In the question frame the probability of group $J$ is $\operatorname{tr}(JD)$ using its diagonal selector. The unnormalized updated moment is $JDJ$ since each retained column contributes with its selection probability. Thus the repair induces the Lüders branch on this domain. It fixes every mixture certain of $J$, including a column with a relative sign inside the pair. The formula admits a completely positive extension by one Kraus operator. The experiment realizes a real sector. It supplies neither arbitrary complex preparations nor all composite instruments.

### A bound for the old memories

Condition on $Q$ followed by $P$. **Only then** choose among three continuations. The first asks fine $F$ and measures the chance $e$ of leaving $P$. The second asks fine $G$ and measures the chance $t$ of index 0. Put $s=b^2=(3+\sqrt5)/8$.

For a fresh pair the probability of any tag is at most one half. For any of the sixty turns except $G_0$, the probability of $G_0$ is at most $s$ by the relative permutation table. For $G_0$ itself it is one, with chance $1/4$ of leaving $P$ in the other test. Therefore any mixture fixed before learning the continuation obeys

$$
t\le s+4(1-s)e.
$$

This includes arbitrary randomization based on the earlier journal if the subsequent responses still use the calibrated instruments. A device that can change its memory after learning the question falls outside the bound.

On opening index 1 only $G_0$ contributes to $Q$. Its retained squared length in $P$ is $3/4$. Thus $QP$ has probability $3s/4$ under both rules and both give $e=0$. Keeping both terms gives $t=3/4$. Privately selecting a label gives $t=(a^4+b^4)/(3/4)=7/12$.

### A return that must cancel

The third continuation asks the $Q$ grouping, the $P$ grouping and fine $F$. Score the entire string $QP\bar QP$ ending in 1 or 0 per assignment to this continuation. In the order $(1,0)$ of $P$, one trip from $P$ through $Q$ and back has matrix

$$
A=\begin{pmatrix}s&1/4\\1/4&1-s\end{pmatrix},\qquad
B=I-A,\qquad AB=dI,\qquad d=(3+\sqrt5)/32.
$$

Here $B$ uses the other outcome $\bar Q$. The two paths to index 0 cancel. Keeping both terms predicts $d^2$ for index 1 and zero for 0. When a fine label is chosen privately, the entries for the trip through $Q$ are $s^2,1/16,1/16,a^4+1/16$ in row order. The other trip exchanges the diagonal entries. Multiplication gives $(11+3\sqrt5)/512$ and $2d^2$ respectively. The independent reader sums over every allowed path, checking all public branches and all four openings against the service.

### A limit on finite memory

Suppose these questions remain available for arbitrary lengths with the same responses. Start on index 1. Request $n$ successful trips through $Q$ then $m$ through $\bar Q$, ending in fine index 0. The probability is the square of the off-diagonal entry of $B^m A^n$. It vanishes exactly for $n=m$. Indeed $AB=dI$ and $A$ has two distinct eigenvalues strictly between zero and one. For unequal counts the remaining positive power of $A$ or $B$ has a nonzero off-diagonal entry since the two eigenvalues stay distinct and the coordinate axes are not eigenvectors.

In a classical implementation with $M$ possible memories and fresh randomness, each prefix leaves a nonempty support among the memories. If two such supports coincide, every continuation has the same possible outcomes on both. The matching suffix distinguishes them. This argument includes any retained journal, counter or controller information used by the future service in the memory cost. It excludes a fixed finite set of classical memories for **unbounded exact repetition**. It imposes no such impossibility on these finite books. The successful long strings can be very rare.

## 2b · Shared predictions

For each size and rule run 120 complete settlements. The first and last observers agree on all opening reports. Read subsequent pages at the direct peers. The audit checks every delivered copy through coverage and all three work orders on the first seed of each condition.

| Homes | Retention | $QP$ | Inside $P$ | $G_0$ | Return to 1 | End in 0 |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 20 | Both | 1170/2400 | 379/379 | 270/376 | 23/831 | 0/831 |
| 20 | One | 1157/2400 | 401/401 | 199/373 | 36/782 | 35/782 |
| 80 | Both | 4743/9600 | 1571/1571 | 1158/1560 | 93/3204 | 0/3204 |
| 80 | One | 4691/9600 | 1605/1605 | 900/1539 | 110/3151 | 177/3151 |

All twenty frequencies agree with their predictions within simultaneous 95 percent Hoeffding radii $\sqrt{\log(800)/(2N)}$ using each displayed denominator $N$. The independent ideal tickets give common probabilities after the renaming. Condition on the assignments and any required selection for each comparison. Seeds give deterministic replays. The exact zero follows from cancellation. Its finite sample alone would give an upper bound.

For the separate planned exclusion use one-sided binomial tails at $0.05/8$ each. With $n$ successes in $n$ repeat trials the upper escape bound is $1-(0.05/8)^{1/n}$. For $k$ targets among $m$ use the lower quantile at $0.05/8$ of the beta distribution with parameters $k,m-k+1$. The table rounds the lower bound down and the ceiling up.

| Homes | Retention | Lower $t$ | Ceiling for old memories |
| ---: | --- | ---: | ---: |
| 20 | Both | 0.65638 | 0.67290 |
| 20 | One | 0.46756 | 0.67189 |
| 80 | Both | 0.71364 | 0.65897 |
| 80 | One | 0.55288 | 0.65888 |

Only the 80-home result keeping both alternatives separates the two bounds. This is a local sequential test. A different classical service with richer memory can produce it, as the implementation demonstrates. No propagation, independent proper time, particle or mass follows.

## Replay

~~~sh
python -B -m model.candidate_laws.janus_balance.group_trial
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/test_group.py
~~~
