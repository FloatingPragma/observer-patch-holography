# A clock that keeps its predictions

**2a and 2b · [Five releases](README.md#what-a-comparison-means) · [Replay](read.py).** A comparison at a named cut asks 134 what it can say about 129's last door $J$, from its own earlier receipt sequence. Which readings keep the **same predictions about the same door labels** when the source is moved on an otherwise unchanged core?

## The records at 134

The only incoming neighbour is 129. Each receipt finances one issue. On the signed books the repeated unit at 134 is a receipt and door 0, a receipt and door 1, a receipt and door 2, up to a fixed initial rotation. There are no payload labels. Every finite window of completed pairs ending at a positive credit, of fixed length within the available past, tells exactly the last door and no more. The absolute count from opening is additional information. Each admissible count determines its entire local prefix on the given opening.

Compare three scores across one period of $N$ root entrances. For each available reading $z$ collect the counts $n_{zj}$ of the three possible answers $j$. Write $n_z=\sum_j n_{zj}$. Use the empirical conditional entropy and minimum number of prediction errors
$$
 H=\frac1N\left(\sum_z n_z\ln n_z-\sum_{z,j}n_{zj}\ln n_{zj}\right),
 \qquad E=\sum_z(n_z-\max_j n_{zj}).
$$
Ignore terms with zero count. These are optimal scores on the registered tables. They do not assume 134 is told that an entrance occurred or is given its index.

* **Prefix** uses the full local credit from opening.
* **Cycle** uses that credit modulo $M$, the number of 134 receipts per root cycle. Only the possible split at the two ends of the window changes. This merges the two parts of that local interval.
* **Phase** uses credit modulo three, equivalently the last numbered door at 134.

| Inlet | $N$ | $M$ | Prefix $H$ | Cycle $H$ | Cycle $E$ | Phase $H$ |
|---:|---:|---:|---:|---:|---:|---:|
| 38 | 16,784 | 576 | 0.8670437014 | 0.8684605852 | 8,244 | 0.9887833293 |
| 37 | 16,784 | 192 | 0.8689274213 | 0.8690406898 | 8,304 | 0.9887833293 |
| 64 | 772,064 | 155,664 | 0.8466119588 | 0.8466149098 | 360,703 | 0.9888400243 |
| 96 | 772,064 | 155,664 | 0.8466136647 | 0.8466149098 | 371,599 | 0.9888400243 |
| 56 | 772,064 | 3,312 | 0.8692806362 | 0.8694173989 | 382,041 | 0.9888400243 |

Entropies in nats are rounded down within $10^{-10}$ using [rational log bounds](../PRICE.md#checks-and-scope). Inlets 64 and 96 give exactly equal cycle entropies. Even the integer coefficient of every $\ln k$ in the two expressions is the same. Yet the best error counts differ by **10,896**. A transformation preserving just entropy can miss a prediction.

For the original comparison 38 to 64, the uncertainty given the absolute count **falls** even though the phase uncertainty rises. With the very same work change from 38 to 56 both rise. Inlet choice is a physical preparation. A useful reading for identifying it may be unsuitable for describing the unchanged work chart.

## Which repeating readings transfer?

Here is one explicit calibration criterion. A repeating clock has $m$ distinct readings in order, advancing once per receipt. A change of its origin may rotate the readings. Require the joint frequencies of reading and $J$ to agree under each change of inlet within a core after one such rotation. Retain the named directions. This is an additional demand on a proposed **inlet-independent** description. The source-sensitive information in the rest of the book remains physically available.

For an arbitrary positive integer $m$, compare complete joint periods of the recurrent continuation. This extension uses the proved cycle of the core driven by further separate entrances, with no assertion that an exhausted finite deposit continues. Let $d=\gcd(m,M)$. On each additional full core cycle the phase shifts by $M$ modulo $m$. Over $m/d$ cycles each cut occurs once at each residue compatible with its first reading modulo $d$. Thus only the credit modulo $d$ is informative. Extra copies contribute uniform labels. When $m$ divides every $M$ the original single cycles already give the comparison.

**The classification on these five placements** is
$$
 \gcd(m,2^6 3^2\cdot23\cdot47)\ \in\ \{1,3\}.
$$
The number inside the gcd is the least common multiple of the five values of $M$. In particular if the report must still identify 134's own last door, its entire informative content is the three-phase reading. If it must also repeat after each single core cycle, this forces $m=3$.

**Proof.** Periods one and three pass directly, with the same calibration at 134 in each placement. The preceding reduction proves sufficiency, including arbitrary coprime factors. A match for period $m$ implies one for each divisor, by reducing both phases and the origin offset. Four failures therefore suffice. Use the three columns for last payment by 129 to 64, 134 and 96 in that order.

| Divisor | Inlets | Distinguishing reading |
|---:|---|---|
| 2 | 64 and 96 | At 64 the first column is 125,304 in each row. At 96 it is 123,648 or 126,960. |
| 23 | 64 and 96 | At 64 the first column is 10,896 in every row. At 96 it is 9,936 or 11,040. |
| 47 | 64 and 56 | At 56 the effective modulus is one. At 64 a row has counts $(5328,5760,5337)$, distinguishing the nonleaf doors. |
| 9 | 38 and 37 | At 37 the effective modulus is three. At 38 one row has $(614,0,597)$, whose odds differ from $(1840,0,1792)$ at 37. |

The reader checks differing conditional distributions even allowing an arbitrary permutation for each failed divisor. A nine-phase test on core II alone would miss the obstruction. The clock class here includes the distinct recurrent readings of a fixed deterministic counter advancing by its current reading. A coarsened display with hidden memory, nonperiodic timing, or extra received information needs its own test.

## Why a leaf gives a transferable entropy difference

Let $B$ indicate $J$ paying 134. Under the uniform legal census, if $B=1$, 134 must point to one of two collector doors, with equal probabilities. Otherwise it has three equal choices, independent of which other door 129 used. This follows by changing just the leaf door. The reader checks all nine counts. The [work identity](../PRICE.md#from-closed-purchases-to-the-reading) gives
$$
 \Pr(B=1)=2u/3=(1+3V)/4=368/1049 .
$$
Consequently for **any fixed stochastic report** $Z$ made from the leaf phase alone, $I(J;Z)=I(B;Z)$ is a function of volume and the reporting rule alone. At fixed volume the difference of $H(J\mid Z)$ between surveys equals that of $H(J)$ exactly. The same holds for differentials on any admitted fixed-volume family with that leaf. This covers forgetting the leaf, seeing its last door, or keeping only whether it pointed to 129. It explains why these reports agree on one entropy change while the [three neighbours together](README.md#from-the-clock-to-the-entropy) give a different one.
