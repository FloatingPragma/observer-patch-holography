# Can an echo set the weights of a wave?

[Find the contacts with a later question](RETURN.md) · [Count exchanges with two phases](PHASE.md) · [Test an ambiguity without a gain calibration](REFERENCE.md) · [Measure a full contact budget](BUDGET.md)

**Janus Scatter · echo experiment · 1, 2a and 2b.** A home receives three signs. Which answer should it send back? Reading one direction on a second axis and back again gives a rule whose **mean** reflects the three inputs about their average, with gain $3/5$. Fresh replies on both spheres distinguish reversal from a positive return. Individual runs transport signs by classical permutations. A calibrated duration remains open.

This experimental service changes [Janus Scatter](../README.md). [Janus v1](../../janus/README.md) is the reference. The final law remains open.

[Recover the rule from constraints](CONSTRAINT.md) · [Plan](PLAN.md) · [Two steering rules](COMPARISON.md) · [Local operation](law.py) · [Readings](receipts.jsonl) · [Checks](test_wave.py)

## 1 · What sets the gain?

Take equal transmission to the other two slots, negative return and positive gain on a uniform input. If every pattern loses the same fraction of its length, the uniform and zero-sum subspaces have opposite eigenvalues of equal magnitude. Thus the mean map is $gR$, where $R=2J/3-I$ and $J$ is the three by three matrix of ones. On $(1,1,-1)$ the third component of $R$ gives $5/3$. A sign has mean at most one, so **$g\le3/5$** in this linear class.

The apparatus supplies the three ordered contacts, the [Janus probe distribution](../../janus/SPEC.md), the question axes A and B at ports 0 and 1, and the steering instruction. At opening, each contact reads an independent fair orientation of A on A. At each active entry read each incoming orientation $s$ on B, then that answer on A. Select the odd slot of the preceding outgoing second reports. On unanimity try the incoming second reports, then take slot zero. The last fallback occurs in 12,695 of 204,800 choices on 20 homes and 56,486 of 901,120 on 80. Keep every choice.

Write $w=sZ$ for the B verdict and $W=sZZ'$ for the return. Fresh probes give independent signs $Z,Z'$ of mean $d=1/\sqrt5$, the overlap of A and B. Reversing the pole preserves the verdict and reverses the second report. Hence the second reports $y,Y$ are independent fair signs independent of $Z,Z'$.

* **Echo.** If the selected pair has $W\ne s$ and $y=Y$, reverse all three signs and send each back. Otherwise rotate the triple one slot in the sense of $y$. Read each departure on A. The failure probability is $(1-d^2)/2=2/5$. The return thus has probability $1/5$, and each rotation has probability $2/5$. The mean matrix is exactly $(3/5)R$. These probabilities hold given the entire past. Fresh probes at distinct homes give independent steering decisions even when the slot choices share a record.
* **Positive control.** Omit the sign change on a return. With the same draws all echo routes agree. The mean matrix has diagonal $1/5$ and other entries $2/5$.
* **Literal comparison.** The [original instruction](COMPARISON.md) tests $sw\ne W$ on agreement, equivalent to $Z'\ne s$. The return probability is $(1-sd)/4$. The two implementations exposed the mismatch before the panel. Keeping this convention in both programs gives 31,006 and 183,662 differing routes between reversal and positive control on the two sizes. Its reversal does **not** give the claimed linear map. At the first step, conditional on the incoming triple, its expected outgoing sum is $(1+sd)/2$ times the incoming sum. Independent opening signs therefore give a mean fresh B verdict of $d^2/6=1/30$ instead of zero.

## 2a · What the receivers predict

Each home takes its first three received verdicts in local order. Pool them into $x$ on $m=3n$ directed slots. The [detector](detector.py) matches the fresh B answers by author and slot from the neighbours' receipts. Only those verdicts enter the output $b_t$ after $t$ transfers. The route, later sharp answers and forwarded openings stay hidden. The contact chart is supplied.

Let $S$ exchange the ends of each contact and $U=SR$, applying $R$ at every home. In the echo experiment the mean arrival vector given $x$ is $g^tU^tx$. Its home totals $F_t$ obey $F_{t+1}=2gAF_t/3-g^2 F_{t-1}$ for $t\ge1$, with $A$ here the adjacency matrix. Indeed each home sends out $g$ times its total, and the next reflection subtracts the arriving component on each side. Dividing by $g^t$ gives the discrete wave recurrence. The overlap $(U^tx)^\top b_t/m$ has mean $dg^t$. For the positive control replace $gU$ by its actual mean step $V$ in the trace $d\,\mathrm{tr}((U^t)^\top V^t)/m$.

| Rule | Homes | 0 | 1 | 2 | 3 | 4 | Back | Next slot |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Echo reversal | 20 | .4472 | .2695 | .1606 | .0961 | .0572 | −.0854 | −.0349 |
| Echo reversal | 80 | .4476 | .2691 | .1595 | .0958 | .0573 | −.0908 | −.0353 |
| Echo positive | 20 | .4472 | .2115 | .0968 | .0427 | .0098 | .0933 | .0324 |
| Echo positive | 80 | .4476 | .2085 | .0981 | .0412 | .0177 | .0878 | .0368 |
| Literal reversal | 20 | .4472 | .2618 | .1557 | .0900 | .0579 | −.1072 | −.0407 |
| Literal reversal | 80 | .4476 | .2605 | .1540 | .0897 | .0493 | −.1132 | −.0418 |
| Literal positive | 20 | .4472 | .1964 | .0754 | .0266 | .0025 | .1102 | .0410 |
| Literal positive | 80 | .4476 | .1859 | .0762 | .0283 | .0056 | .1108 | .0450 |

The last columns correlate each input with a fresh answer back along that contact after one transfer and one slot over at the starting home after two. The latter requires a particular turn and a return. The echo predictions are $-d/5$ and $-2d/25$ with reversal and their positives without it.

Both conventions cover all seven planned forecasts per size and sign choice. Echo half-widths are .0190 and .0182, respectively, and literal half-widths reach .0257 and .0399. The rival sign forecast survives at zero in every case and at four for literal reversal on 80 homes. The **bias** separates the two rules. Literal reversal gives .0400 and .0324, both excluding zero. All six other bias intervals include zero.

An alternative chooses one of the five nonidentity permutations uniformly and negates just the fixed slots. This gives the same linear response. Multiply the three opening signs at a home by the three fresh B answers back from its neighbours after one transfer. The input signs cancel. The mean is $3d^3/5$ for echo reversal and $-d^3/5$ for the alternative, since three of its five permutations negate one slot. The readings .0488 and .0452 exclude the alternative.

## 2b · Two local marks

At home 0 count a change of second report on the first unused pair in cyclic order and a failed return on the other. The probabilities are $1/2$ and $2/5$. Stop separately at the first mark through entry four. Score the **next** B overlap, with zero for a missing mark. Conditioning through the stop leaves the selected comparisons and next probes unbiased. For probability $p$ the prediction is

$$
d\sum_{j=1}^4 p(1-p)^{j-1}g^j.
$$

| Mark | Prediction | 20 homes | Misses | 80 homes | Misses |
| --- | ---: | ---: | ---: | ---: | ---: |
| Changed report | .1901 | .1902 | 135 | .1894 | 63 |
| Failed return | .1649 | .1657 | 262 | .1665 | 140 |

The count changes with transfers and stays fixed during a silent wait. It supplies no duration. The [missing interval](BARRIER.md) persists even with immediate dispatch. For example, assign commitments labels $2r$ at entry $r$ and each flight cost one. Delay only home 0's third entry by less than one unit. Every required word can arrive in time, both marks stay fixed and the intervals adjoining that entry change. Comparing these intervals requires a separate instrument sensitive to such a delay.

## Uncertainty of the readings

The [analysis](analysis.py) uses one settlement per sampling unit. Under independent ideal openings and fresh probes each of three families has simultaneous 99 percent coverage. The 28 echo scores, 28 literal scores and 14 extra comparisons have separate error budgets. All 14 extra intervals cover their predictions. The seeded replays check the implementations. Independence of the draws is an assumption.

For $N$ releases, variance bound $v$ and individual tail allocation $\alpha$, every score lies in $[-1,1]$. The two-sided Bernstein half-width is $a+\sqrt{a^2+2v\log(2/\alpha)/N}$ with $a=2\log(2/\alpha)/(3N)$.

**Echo.** A score has form $(Hx)^\top DMx/m$ for a fixed contraction $H$, the product $M$ of $t$ signed permutation steps and fresh diagonal B errors $D$. Steering is independent of the fair opening signs. The terminal variance contributes at most $(1-d^2)/m$. Conditional on $M$, pairing equal indices in the quadratic form over $x$ bounds the off-diagonal variance by $2d^2/m$.

For the remaining trace expose the steps $G_j=SP_j$ in order, of common mean $V$. At step $j$ the change in conditional expectation of $\mathrm{tr}(H^\top M)$ is $\mathrm{tr}(B(P_j-\mathbb E P_j))$ with $B=G_{j-1}\cdots G_1 H^\top V^{t-j}S$. The three by three blocks of $P_j$ are independent. Using $\mathrm{tr}(C)^2\le3\|C\|_F^2$ on the diagonal blocks bounds the conditional variance by

$$
3\mathbb E\|B(P_j-\mathbb E P_j)\|_F^2
=3(\|H^\top V^{t-j}\|_F^2-\|H^\top V^{t-j+1}\|_F^2).
$$

Summing the orthogonal increments gives at most $3m$. Scaling by $d^2/m^2$ and adding the other terms gives $v=1.8/m$. Use $\alpha=.01/28$.

**Literal.** For each disjoint pair of scores take $L=(z_1-z_2)^2/2$. It has mean equal to the variance and lies in $[0,2]$. The chord bound $e^{-L/2}\le1-(1-e^{-1})L/2$ and independence give the upper variance bound

$$
v=\min\left(1,\frac{\sum L+2\log 5600}{(N/2)(1-e^{-1})}\right)
$$

except with probability $1/5600$. Allocate another $1/5600$ to Bernstein using the true variance and widen on the event covered by this bound.

**Extra comparisons.** Use $\alpha=.01/14$. For the eight biases take $v=1/m$. Conditional on the slots, different homes have independent opening triples and fresh probes, a common expected outgoing sum and second moment three since a turn or reversal preserves the squared sum. For the two triple products use $1/n$ by cancellation and disjoint steering and terminal draws. For the four stopped scores add $(dg)^2/4$ to $1.8/m$ since their conditional means range from zero to $dg$.

## How many complete transfers could be hidden?

This [separate bound](timing.py) assumes one random count $K\ge0$ for the entire release, independent of the opening, steering and terminal probes. The count has the same distribution in independent releases for each tested delay. It compares repetitions of the same transfer kernel, including counts beyond the recorded window as mathematical alternatives. It excludes neither local waits nor a choice triggered by the measured route.

Write $C_j=\mathrm{tr}(U^j)/m$. The [short walk check](test_wave.py) gives $C_0,\ldots,C_4=1,0,1/9,0,17/81$. For $t<4$ use the overlap with $U^t$. Its conditional mean divided by its target $T=dg^t$ is $g^{K-t}C_{|K-t|}$. For $K\ne t$ the ratio has magnitude at most $.36$ by the short traces and $|C_j|\le1$.

At four use $H=(81U^4-17I)/98$ to remove the zero-transfer response. This contraction gives $T=dg^4(64/81)$. The ratio becomes

$$
g^{K-4}\frac{81}{98\cdot64}(81C_{|K-4|}-17C_K).
$$

For $K=0,1,2,3$ this gives $0,0,25/98,0$. For $K=5,6,7$ the short traces bound its magnitude by $.132,.121,.048$, respectively. For $K\ge8$ the bound is $g^4(81/64)<.165$. The limiting mean is zero.

Thus the mean deficit $\Delta=T-\mathbb E z$ is at least $.64T\Pr(K\ne t)$. The conditional means lie in $[-.36T,T]$, so their variance is at most $1.36T\Delta$. Put $p=\log(1000)/N$. One-sided Bernstein gives

$$
\Delta\le T-\bar z+4p/3+\sqrt{2p(1.8/m+1.36T\Delta)}.
$$

Solving this inequality gives the following upper limits on the probability of a different count, rounded up. These ten bounds share a separate 1 percent error budget under the count model.

| Homes | 0 | 1 | 2 | 3 | 4 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 20 | .076 | .112 | .196 | .321 | .659 |
| 80 | .093 | .133 | .230 | .350 | .687 |

## Replay

The [panel](panel.py) uses every opening from 53800000 through 53802047 at 20 homes and 53900000 through 53901023 at 80. Each service runs until coverage and the last receipt. The [two implementations](release.py) compare complete books under different ready orders, including forwarded openings. The [receipts](receipts.jsonl) give the SHA-256 digests and integer counts.

From the repository root set OPH_REPLAY_KERNEL to the [pinned Collider](../../janus/pinned.mjs) kernel directory. Use an unused output path.

~~~sh
set -o pipefail
d=model/candidate_laws/janus_scatter/echo_wave
p=model.candidate_laws.janus_scatter.echo_wave
out=$(mktemp -d)/settlements
python -B -m "$p.panel" "$OPH_REPLAY_KERNEL" "$out"
python -B -m "$p.reader" "$out" | diff "$d/receipts.jsonl" -
python -B -m "$p.analysis"
python -B -m "$p.timing"
python -B -m pytest -q -W error --confcutdir="$d" "$d/test_wave.py"
~~~
