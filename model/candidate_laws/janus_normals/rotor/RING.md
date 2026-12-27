# Two witnesses for the original verdict

**Janus Normals · nearest orientation · 2a and 2b.** A comparison of earlier signed directions selects a common qubit reference at every input without recoding any answer. In the class below, two independent witness signs are necessary for any common positive radius. Two suffice for the largest possible radius. The witnesses can be checked after settlement. No independent duration has been measured. The final law remains open.

[Plan](RING_PLAN.md) · [Reader](ring.py) · [Counts](ring.jsonl) · [Exact and replay checks](test_rate.py) · [Unselected experiment](RATE.md)

## 2a · Which records agree on a reference?

Home 0 compares the first direction received from 8 with its own first answer. As in the [unselected experiment](RATE.md#2a--what-changes-on-a-single-page), let $P$ be its oriented axis, $u$ the input to its second comparison, $r$ the resulting signed direction and $Q,w$ the last question and verdict. Fix $P,u,Q$ throughout. A witness is another home with a local second comparison. We read the sign of the dot product between its first two signed answers when they are oblique. Call the other outcome a tie and use no sign.

Put $d=1/\sqrt5$. For the given apparatus each direction $r$ has weight $(1+u\cdot r)/12$. Each witness gives a tie with probability $1/6$ and a sign $\pm$ with probability $5(1\pm d)/12$. We seek a subset with mean $dP$, chosen without $w$. The last comparison then predicts

$$
\mathbb E[w\mid P,u,Q,\text{accepted}]=Q\cdot F_P(dP)=d\,Q\cdot P.
$$

Individual directions can still turn. The question is whether the earlier readings select a stationary average while the last verdict sees that individual change.

| $P\cdot u$ | Keep these records | Probability |
| ---: | --- | ---: |
| $1$ | $P\cdot r=d$ | $5(1+d)/12$ |
| $d$ | $P\cdot r=d$ and $r\ne u$ | $1/3$ |
| $-1$ | $P\cdot r=d$ | $5(1-d)/12$ |
| $-d$ | $P\cdot r=d$ or $r=\pm P$, and in either case require $\lvert u\cdot r\rvert=d$ and two signs opposite to $u\cdot r$ | $5/72$ |

For parallel inputs the five directions on the positive ring have equal weight. For $P\cdot u=d$ remove $u$ from that ring. The four remaining directions lie in two reflected pairs. Their transverse projections along $u-dP$, divided by $1-d^2$, are $(5d-1)/4$ and $-(5d+1)/4$. The weights are proportional to $1+d$ and $1-d$ respectively, so the projections cancel. In this class adding the two axial endpoints would also preserve the mean. The experiment keeps the planned four directions.

For $P\cdot u=-d$ the ring already excludes $-u$ with probability one. The two pairs now have the opposite weights. Keeping the ring alone leaves the mean $dP+(u+dP)/2$. The two witness signs reverse the ratio of the pair weights because $(1\mp d)(1\pm d)^2=(1-d^2)(1\pm d)$. This restores cancellation. The same selection on the axial endpoints gives them relative weights $1+d$ to $1-d$, also with mean $dP$. The whole accepted mass conditional on two oblique witnesses is $1/10$. Multiplying by $(5/6)^2$ gives $5/72$.

### Why two signs?

Consider filters at each fixed $P,u,Q$ that accept by $r$ and the outcomes of independent witnesses, with arbitrary rational acceptance probabilities for each combination. This includes deterministic selection and additional fair bits of bounded length. Require positive acceptance at every input and one conditional mean $tP$ with $t>0$. No terminal verdict, sign recoding or extra biased random source is allowed. A witness is the specified comparison. An arbitrary message from another home can carry more information.

At $u=-P$ the answer $P$ has zero probability. Every available direction has $P$ projection at most $d$. Thus $t\le d$.

Here is a stronger obstruction for one sign. In $\mathbb Q(d)$ write $[a+bd]_0=a$, $[a+bd]_1=b$ and $(a+bd)'=a-bd$. Let $B$ be the accepted probability and $N$ the unnormalized accepted $P$ projection. Then $t=N/B$. All nonzero elementary probabilities remain positive under conjugation, so $B'>0$. A tie supplies no bias and can be included by mixing a rule that ignores the sign with one that reads it. It suffices to consider the two probabilities $(1\pm d)/2$ on an oblique witness.

* At $u=-P$, the weights on the positive ring contain $(1-d)(1\pm d)$. Conjugation can only increase them. Weights on the negative ring can only decrease. The projections $\pm d$ reverse and the remaining axial direction $-P$ stays negative. Therefore $N'\le -N$ and $t'<0$.
* At $P\cdot u=-d$, put $X=r\cdot(-u-dP)/(1-d^2)$ and $Z=P\cdot r$. The transverse sum of $X$ must vanish. For every elementary outcome of weight $b$ with one sign the table below gives $4[bX]_0+[bZ]_1\le 0$. Sum with the rational acceptance factors. The transverse term drops out, so $[N]_1\le0$. Hence $N'\ge N$ and $t'>0$.

The same $t$ cannot have both conjugates. Ignoring the witness covers zero signs as well. This obstruction uses the exact direction probabilities and rational acceptance. A freely supplied real selection probability changes the problem.

### Exact certificate and maximum yield in the difficult class

The first pair of columns gives $60(4[bX]_0+[bZ]_1)$ for one sign. The last three give $60([bX]_0+[b(Z-d)]_1)$ for two signs. In each column $b$ is the direction probability times the indicated ordered sign probability, conditional on oblique witnesses. Entries for the two members of each reflected pair have been added. Each member has the same value so the sign bound holds separately. The mixed column applies to either ordering.

| $Z$ | $u\cdot r$ | Count | $-$ | $+$ | $--$ | Mixed | $++$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $1$ | $-d$ | 1 | −5 | 0 | −6 | −2 | 0 |
| $-1$ | $d$ | 1 | 0 | −5 | 0 | −2 | −6 |
| $-d$ | $1$ | 1 | −25 | −25 | −9 | −6 | −9 |
| $d$ | $-d$ | 2 | −10 | 0 | −3 | −1 | 0 |
| $-d$ | $d$ | 2 | 0 | −10 | −3 | −4 | −9 |
| $d$ | $d$ | 2 | 0 | −10 | 0 | −1 | −3 |
| $-d$ | $-d$ | 2 | −10 | 0 | −9 | −4 | −3 |

The twelfth direction has weight zero. To attain $t=d$, the two-sign column sum after selection must be zero. Every entry is nonpositive. Only the four zero entries can contribute. A tie would average over a sign, including at least one strictly negative entry. The rule keeps all four permitted cases. It therefore attains the largest possible acceptance at this radius in this class. The [checks](test_rate.py) compute the table with fractions and separately evaluate the selected mean for all 144 ordered input pairs.

## 2b · What the collectors found

On 20 homes, 2 returns to 0 with witnesses 5 and 8. On 80 homes the ten paths include 8 to 0 with 3 and 7, and 4 to 12 with 19 and 23. The [plan](RING_PLAN.md) freezes the pairing. The collectors at 0 and the last home agree on each book. A witness may itself receive an early third request, but the request uses its independently booked last line. Its first two signed answers come from the local comparisons. Within a panel each witness is used once and no witness is a selected sender or destination. The relay triples are disjoint. Thus conditional on the first inputs and requests the necessary fresh probes and middle lines are independent under the draw model. Selection uses none of the last verdicts. The two analyses of the difficult class share trials.

The table reports the residual along the rotated transverse input and the contrast against leaving each signed direction unchanged. A dash means the transverse direction vanishes identically. The half-width applies to both means and is rounded up. The last column predicts the contrast from each selected $r$ before revealing $w$.

| Homes | Class | Accepted / available | Transverse residual | Turn contrast | Half-width | Predicted turn contrast |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 20 | Parallel | 266 / 436 | — | 0.1510 | 0.2391 | 0.2669 |
| 20 | Near | 731 / 2,156 | −0.0224 | 0.2709 | 0.1443 | 0.2722 |
| 20 | Opposite | 49 / 245 | — | 0.2379 | 0.5570 | 0.2721 |
| 20 | Far | 77 / 1,259 | 0.1507 | 0.1719 | 0.4444 | 0.1749 |
| 20 | Far, ring alone | 440 / 1,259 | 0.2182 | 0.2543 | 0.1859 | 0.2705 |
| 80 | Parallel | 5,276 / 8,636 | — | 0.2651 | 0.0537 | 0.2598 |
| 80 | Near | 14,430 / 43,106 | −0.0078 | 0.2623 | 0.0325 | 0.2715 |
| 80 | Opposite | 1,140 / 5,021 | — | 0.3205 | 0.1155 | 0.2862 |
| 80 | Far | 1,788 / 25,157 | −0.0125 | 0.1839 | 0.0923 | 0.1742 |
| 80 | Far, ring alone | 8,511 / 25,157 | 0.2148 | 0.2762 | 0.0423 | 0.2663 |

The transverse prediction is zero except for the ring alone, where it is 0.2134 and 0.2105 respectively. Both control intervals exclude zero. On 80 homes the two-witness interval and the control interval are disjoint. All four selected classes resolve the turn there. On 20 homes only the near class and the ring control resolve the turn. All 50 simultaneous 95 percent intervals cover the planned predictions, including the other two residuals and acceptance fractions. These comparisons test averages. The fixed-input identities above follow from the finite probability calculation.

### A reference still needs a clock comparison

The selected raw reference gives a [modular interval](RATE.md#which-modular-interval) of $\pi/(5\log((1+d)/(1-d)))$, about 0.652850. This is the interval for the specified conditional qubit. Even at $u=P$ the full unselected ensemble on the very same pages gives radius $1/3$ and interval $\pi/(5\log 2)$, about 0.906472. Both describe the same turn. No common interval even modulo cycles can serve both without a rate conversion. The ratio $(1+d)/(1-d)$ has quadratic norm 1 and 2 has norm 4. No positive powers can coincide.

The analysis can use the witness marks after collection. It gives no evidence that home 0 possessed both marks during the exchange or that the selected interval advances during a wait. For an independent timing test, read the same instrument at two matched events and predict a third, varying waiting independently of the transmitted requests.

## Replay

Set KERNEL to the [pinned Collider directory](../RESULTS.md#replay). The nearest service was unchanged. Each opening matched the separate Python run on every recorded page and the full journal digest. The [records](ring.jsonl) give the digest over all openings, each sender, destination and two witnesses, then rejection and acceptance counts. Each score stores the signed verdict sum and two pairs for the offset and target in units of $(1,\sqrt5)/20$. The first three target pairs store twice the ring control shift. The other classes predict zero for those scores.

~~~sh
set -o pipefail
m=model.candidate_laws.janus_normals.rotor
d=model/candidate_laws/janus_normals/rotor
python -B -m "$m.ring" "$KERNEL" | diff "$d/ring.jsonl" -
python -B -m "$m.ring"
OPH_REPLAY_KERNEL="$KERNEL" python -B -m pytest -q -W error --confcutdir="$d" "$d/test_rate.py"
~~~
