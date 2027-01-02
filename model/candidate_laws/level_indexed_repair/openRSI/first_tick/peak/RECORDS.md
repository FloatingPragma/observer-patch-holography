# The single-tick comparison on all fourteen receipt records

**2a · PC-005056.** Observer 19 reads the gap between consecutive receipts from 8. A 1 means one outgoing triple intervened at 19, a 0 means two did. The first 101 receipts give 100 bits. On **each full record** in the 704 supported settings, every autonomous classical predictor with $1\le d\le18$ states satisfies

$$
P_d(w)<P_d(0^{D-1}1),\qquad D=D(w).
$$

Here $P_d$ is the largest probability of the specified record over fixed output and transition rules and initial distributions on d states. D is the number of states needed for certainty. The right side uses the complexity of the **whole** record. For the [shorter segment](../BOOK.md) it would be 19. Here it ranges from 48 to 81.

**Counting all memory sizes below D.** The first test below gives 295 strict comparisons. The [first cut](CUTS.md) adds 151 strict and 156 allowing equality. The [second cut](HIGH.md) adds 14 strict. The [half-probability argument](HALF.md) settles equality in all 156 cases, giving 610 strict and six ties. [A cut after a prefix](REMAINDER.md) adds 60 more strict cases. This gives **670 strict, six ties and 233 open** among 909 word and memory pairs. All ties established so far use one fair choice at a revisited state.

The [replay](records.py) uses the [same books and turn counter](../../two_states/clock.py) for level-indexed repair v0.1, bounded Level 202, seed 1486. This is a retrospective comparison on the local receipt index of observer 19. Each predictor may know the setting at initialization. Each later request is identical, with no outside information. The actual receiver continues to receive traffic from 8. The comparison concerns that record queried from a separate autonomous predictor. The settings supply no sampling probabilities, physical time unit or independent oscillator.

## Exact domain

All five positions of 1 are specified by $(i,i+1,i+19,b,e)$, counting from one. The other 95 bits are zero. Every table row has the strict result for d from 1 through 18. The last two columns list additional comparisons at $18<d<D$. A dash means none proved in that column. The last column uses the [bounded-wait argument](SATURATION.md) to turn a weak comparison into a strict one.

| i | b | e | Settings | D | Extra strict | Extra strict by bounded waits |
|---:|---:|---:|---:|---:|---|---|
| 20 | 43 | 47 | 64 | 48 | — | — |
| 20 | 45 | 51 | 64 | 52 | — | — |
| 20 | 47 | 55 | 64 | 56 | — | — |
| 24 | 53 | 63 | 16 | 64 | — | 19 |
| 24 | 55 | 67 | 16 | 68 | — | 19 |
| 26 | 49 | 61 | 64 | 62 | 21, 22 | — |
| 26 | 55 | 62 | 64 | 63 | 21, 22 | — |
| 34 | 57 | 61 | 64 | 62 | 21, 22 | 23–25 |
| 34 | 59 | 65 | 64 | 66 | 22 | 23–25 |
| 34 | 61 | 69 | 64 | 69 | 19, 23 | 24, 25 |
| 38 | 67 | 77 | 16 | 77 | 20, 21 | 26–28 |
| 38 | 69 | 81 | 16 | 81 | 21–23, 27 | 28 |
| 42 | 65 | 77 | 64 | 77 | 20, 26, 27 | 28–31 |
| 42 | 71 | 78 | 64 | 78 | 20, 26, 27 | 28–31 |

## A lower bound for the comparison tick

For $D>2d$ the best value in this construction is now known [in closed form](INTERSECT.md#consequence-for-the-equal-block-construction). The exhaustive lower-bound calculation below still applies.

Use the enhanced multicyclic construction in [Appendix B](https://arxiv.org/abs/2104.02467). Try each block length $1\le k\le d$. Use $n=\lfloor d/k\rfloor$ successive blocks of k states and then a tail of $d-nk$ states. Shorten the first pass by starting z states into the first block, where $0\le z<k$ and $z\equiv d-D\pmod k$. Put $m=(D-d+z)/k$.

Progress along the states. At each block end advance with probability $p=n/(n+m)$ and otherwise return to the start of that block. Each return costs the full k uses, including a return in the first block. The tail takes its specified number of uses. Emit 1 only on completion, with all earlier outputs 0. If the tail is empty, completion is the final advance. The tick occurs at D precisely for m returns in total. The allocations of m returns among n blocks give the attainable probability

$$
\binom{n+m-1}{m}p^n(1-p)^m.
$$

Take g to be the largest of these d rational values. We only need $P_d(0^{D-1}1)\ge g$.

## What a prefix costs

Let $U_t$ be an upper bound on the probability of the first t bits. Begin with $U_0=1$. Keep $U_{t-1}$ as an option at t. For a complete gap of a uses ending with a 1 at t, starting just after the preceding 1 or at the beginning of the record, use the [single-tick theorem](README.md) when $a>d$. This gives the additional option

$$
U_{t-a}c_{\max(1,\lfloor d/(a-d)\rfloor)},\qquad
c_j=(j/(j+1))^{j+1}.
$$

For $d=18$ the factor immediately after bit i through bit b is $1\,0^{17}1\,0^{b-i-20}1$. The [gap comparison](../BOOK.md) gives the option $U_i c_{18}$ at b. Use the smallest available option each time. This optimizes products over disjoint factors of the stated kinds. Each factor bound holds for every distribution at its start, including the one induced by earlier success.

## A suffix needs room in a state

Use zero-based offsets t, so that $w[t:]$ starts after t bits. By the [deterministic suffix criterion](../../complexity_five/TWO.md#the-finite-list), D is the first positive t whose suffix occurs in the record with its last bit removed. The first D suffixes are therefore pairwise incompatible. An earlier one beginning with a later one would give just such an occurrence.

Suppose the predictor succeeds with probability p on the full record. For each $0\le t<D$, choose a state maximizing the probability of $w[t:]$. This maximum is at least $p/U_t$ by conditioning at t. At one state the probabilities of all suffixes assigned there sum to at most one by incompatibility. Thus

$$
p\sum_{t=0}^{D-1}\frac1{U_t}\le d .
$$

There is also an integer test. If $p\ge g$ and K is a positive integer, give each suffix charge $\lceil Kg/U_t\rceil-1$. This is strictly less than K times its probability at the chosen state. Each state can carry at most $K-1$ units. If the total exceeds $d(K-1)$ then $p<g$. To exclude only $p>g$, the larger charge $\lfloor Kg/U_t\rfloor$ works by the same argument.

**Example.** At $(i,b,e)=(20,47,55)$ and $d=18$, $D=56$ and $g=27/256$. The 56 prefix bounds used for the suffix test are 20 copies of 1, 27 copies of $c_9$ and nine copies of $c_9c_{18}$. The sum bound alone gives about 0.10617, just above g. With $K=10$ the strict charges are 1, 3 and 8. Their total $20+81+72=173$ exceeds the capacity $18\cdot9=162$. The strict comparison follows.

Run **python3 -IBS records.py** here. For the 252 word and dimension pairs through 18 states, the final product alone proves 158 strict comparisons, the suffix sum a further 93 and the integer test the last one. The replay tests $1\le K\le20$. Beyond 18 states it certifies 21 strict comparisons directly and checks the hypotheses giving another 22 strict comparisons. The remaining 614 pairs with $18<d<D$ are unresolved by these tests. For $d\ge D$ both words are possible with certainty.
