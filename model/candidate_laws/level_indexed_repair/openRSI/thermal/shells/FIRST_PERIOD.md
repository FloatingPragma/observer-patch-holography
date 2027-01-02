# A one-count choice at 40 changes the minimum at 23

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** At 40 read the mark of 19 on receipts 1, 4, 7 and every third receipt thereafter. It starts at **120**, one below 19's count of **121** at the purchase. With the first mark clipped at 121, two proposed clock prices require **two versus four occupied energies** for the same binary readings at 23. With the raw mark, both require **eleven** at the largest native purchase.

[Native records](extra_ten.json.gz) · [Payout sizes and matching](LAUNCH_CLOCK.md) · [Exact reader](first_period.py) · [A different timing test](TWO_GAPS.md)

## Match the readings first

Use command one after first clearance, zero shift and route, thresholds 113 and 118. Buy $N=20r$ each at 21 and 38. O has no further grant. In X give 10 one additional unit simultaneously. Compare within each priority. We use $N=40,60,80,100,120$ and both priorities. Count locally from the purchase.

At 23 stop at the **completed payout** containing its payment to 40 with ordinal $j=1,4,7,\ldots$ among such payments. Ask whether it issued one or more than one unit in this payout. On these samples the actual sizes are one or two. Each issue to 40 matches its receipt of the same ordinal. There are $2r$ samples.

| Reading | First six samples for $r\ge3$ | Continuation |
|---|---|---|
| Raw mark $m_j$ at 40, O and X | 120, 123, 126, 129, 132, 135 | add three each time |
| Payout size at 23, O | 1, 1, 2, 1, 2, 1 | alternate 2 and 1 |
| Payout size at 23, X | 1, 1, 1, 1, 1, 1 | always 1 |

The full endpoint records of 19 and 40 agree across O and X, even including the arriving mark and debits. In X one constant answer suffices for the sampled question. Test O separately. The two receivers cannot identify the preparation from these histories alone.

## Which time comparison?

At 40 propose dates proportional to $p j+q f_j$ with arbitrary origin. Compare the raw difference $f_j=m_j-121$ and the [clipped difference](fronts.py) $f_j=\max(0,m_j-121)$. Subtracting the first raw mark itself gives the same intervals as the raw difference. These choices test [mark prices](MARK_PRICES.md) on a **command-one** trial. Their performance on other purchases does not establish either price here.

Let the later intervals **at 23** be $\Delta>0$, the first one $\beta\Delta$. This requires the normalized receipt intervals at 40 to transfer to 23's corresponding completions. Stationary rate conversion and fixed delay from completion to receipt suffice. Test handling independently, particularly when two units leave together. The price at 40 alone cannot establish proportional transfer. The [order check](two_gaps.py) permits both assignments on all 20 native books. It inserts each receipt strictly between its own payout completion and the next one, with the same positive delay.

| Clock at 40 | First gap in price units | Each later gap | $\beta$ |
|---|---:|---:|---:|
| Raw, either price | $3p+3q$ | $3p+3q$ | 1 |
| Clipped, $p:q=20:19$ | 98 | 117 | $98/117$ |
| Clipped, $p:q=79:77$ | 391 | 468 | $391/468$ |

At 23 use one time-independent autonomous generator including all timing, power, control and memory. On identical copies stop at reproducible dates. Require one passive detector without date, index or other selection signal. The minima concern certain answers on these samples alone. They allow arbitrary energies, a mixed preparation and degeneracies. Purify with an idle reference. The constructions reproduce the sampled answers. They do not derive such a detector in the repair law.

## Raw marks

On O the word `11` followed by $r-1$ copies of `21` has least finite shift $P=2r-1$. Only the first two letters give consecutive ones. A matching suffix can therefore contain at most one letter, and the last letter is 1. Thus each lag from one to $P-1$ occurs between different answers. The [uniform sampling theorem](../../phase_marks/PERIOD.md#a-finite-word-fixes-three-minima) gives exactly $P$ occupied energies at minimum. At $N=120$ this is eleven. The intervals **inside** each group of three receipts need not agree.

**Error control.** If the error at each sample is at most $e\le1/2$, the probability on any $d\le P$ phases of the regular translation, including all whole-turn aliases, is at most

```math
 \frac{d+\sqrt{d(P-d)(P-1)}\,2\sqrt{e(1-e)}}P .
```

Indeed the Gram matrix $G$ of $P$ consecutive translates has unit diagonal and each off-diagonal magnitude is at most $\delta=2\sqrt{e(1-e)}$ by the [mismatch at that lag](FOUR_CYCLES.md#why-the-unknown-spacings-are-constrained). Projecting onto $d$ phase components of the initial vector gives a trace on the sum of the sample projectors bounded by the sum of the largest $d$ eigenvalues of $G$. Each translate carries the same phase probabilities. For the maximizing projection $R$ of rank $d$, use the Hilbert–Schmidt inequality on $R-(d/P)I$ and $G-I$. Their norms are $\sqrt{d(1-d/P)}$ and at most $\sqrt{P(P-1)}\delta$. This proves the bound. For $P=11,d=6,e=10^{-4}$ it is **below 58%**, with no restriction on spectral width. This still assumes the uniform sampled intervals exactly.

## Clipped marks

Use $N\ge60$ in the table of native trials. Reserve the first answer. The remaining answers alternate perfectly. Express energies in units $h_{\rm P}/(2\Delta)$, so the step phase at energy $x$ is $\exp(-i\pi x)$. Here is the complete test for at most four energies.

| Clock price | Fewest energies for O | Least width with at most three energies | Least width with at most four energies |
|---|---:|---:|---:|
| 20 to 19 | 2 | 117 | 7 |
| 79 to 77 | 4 | impossible | 7 |

**The two classes of step phases.** Denote the overlap at separation $u\Delta$ by $F(u)=\sum_x w_x\exp(-i\pi xu)$ with $w_x$ the occupied probabilities. The alternating answers give $F(-3)=F(-1)=F(1)=F(3)=0$. Group terms by the **square** of the step phase. Within each group the energies differ by integers. The four equations are a Vandermonde system on at most four distinct squares, with the initial factor $\exp(3i\pi x)$ included in the coefficients. Each group must have equal total weight on its two opposite phases. There can be at most two groups.

If there are two groups, each is an equal-weight pair. To give the first answer with certainty also requires $F(\beta+1)=F(\beta+3)=0$ because samples three and five give the other answer. The same two-column argument separates the groups. Within each pair the energy difference must be an odd integer $l$ with $\beta l$ even. For $98/117$ the smallest positive choice is 117. For $391/468$ none exists.

**One group.** Shift the lowest energy to zero. The energies are integers and the even and odd indices each carry half the weight. On each parity take the normalized mean of the phases $\exp(i\pi\beta x)$, calling the two results $z_0,z_1$. At the second sample the two parity components add to give a unit vector for size one. At the third they subtract up to global phase, giving the orthogonal size-two vector. The first sample has overlap of magnitude $|z_0-z_1|/2$ with the latter. Thus its error probability is at least

```math
 \frac14 |z_0-z_1|^2 .
```

This is attained for a pure superposition with the stated probabilities by projecting onto that size-two ray and assigning its complement to size one. This same measurement gives every later answer exactly.

With at most three energies, one parity is a singleton. Equality of means then forces every phase to coincide with that singleton, again requiring an odd $l$ with $\beta l$ even. The equal superposition at 0 and 117 realizes the first price.

**Four energies.** For either price put $d=1-\beta$, so $1/7<d<1/6$. For indices 0 through 6 the even phases lie on or below the real axis, the odd phases strictly above it. Their means cannot agree. At indices 0, 1, 2, 7 the phases instead appear in just that circular order, alternating parities. The chords joining the two even and the two odd phases intersect in their interiors. Use the convex weights of the intersection on each chord, scaled by half. This proves attainment at width seven for both prices.

The question about the **number** of energies and the question about **width** have different answers. For example a [stationary pilot](SOURCE_LINE.md#count-cycles-before-either-release) covering the whole occupied width at 23 would require at least 58.5 received cycles per later interval under the first price with at most three energies. With four, 3.5 cycles suffice for spectral coverage under either price. This uses the same transferred duration, and says nothing about the energy density of the gravitating source.

## If the first answer is allowed to fail

At 79 to 77 keep the later answers certain. For two energies the sharp minimum error at the first sample is $\sin^2(\pi/936)$. For three it is $\sin^4(\pi/936)$. Relative to the singleton, every phase of the other parity has odd residue modulo 936 in units of $2\pi/936$, hence real part at most $\cos(\pi/468)$. With one phase use its distance to 1. With two use the distance of their mean to 1. Since $391\cdot79\equiv1\pmod{936}$, the two-level example uses energies 0 and 79 with equal weights. For three use 0, 79, 158 with weights $1/4,1/2,1/4$. The outer phases are equally displaced on either side of the middle one. The projection above attains both errors.

These small probabilities concern exact date ratios and exact later answers. Changing the first ratio by $1/468$ changes $391/468$ into $98/117$. Test that precision including changes of processing and travel time. A fit with more energy levels can also change the answer. No preferred clock price follows from the signed books alone.

Run `python3 -IBS first_period.py` here. It checks both clocks, the sampled answers, the short phase lists and the individual posting boundaries used in [the separate waiting experiment](LATE_PAIR.md).
