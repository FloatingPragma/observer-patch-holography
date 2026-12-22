# Predicting a colour on the last contact

[Duet Counterturn](README.md) changes the action of a ready reply on a signed upper hand. The preparation, turn convention, choice of projector and phase rule are supplied. The final law remains open.

## Why the probability factors

On a sign with reserve $Q$, upper score $g=(3+\sqrt{5})/2$ and $\beta=1/16$, put $\phi=\beta(Q-g)$, $p=\exp(-\phi)$ and $z=\sqrt p\exp(i\phi)$. In [Duet](../../candidate.py) a ready answer multiplies both components by $z$. A wait multiplies both by $\sqrt{1-p}$.

Let $P$ be the upper projector of port 1 at preparation. On an approval conjugate $z$ on its image for a double, on its complement for a vacancy. A partner's wait or a refused payment preserves the personal approval. A personal wait contributes no phase. A single keeps the original rule. Transport the projector by $P\mapsto UPU^\dagger$ on every material port turn $U$ at the sign, including approved holds, and pass it to the new holder on a transfer. The code caches the two by two matrix. Arbitrary precision over an unbounded journey would cost memory. The implementation uses double precision for these finite journeys.

Let $s=+1$ for the double and $-1$ for the vacancy. Let $W$ be the ordered product of turns including the last strict turn. Pull the transported projector back through each turn in order. The sign's incoming fifth vector has become, up to scale and common phase,

$$
W\big[(I-P)+P\exp(-2is\sum_{\rm ready}\phi)\big]e_4 .
$$

Indeed $U^\dagger(UPU^\dagger)U=P$, so in the launch axes every ready factor is diagonal in the same pair of subspaces. Link phases and work filters are scalar on the upper block. An odd transfer reads the displaced single. The two upper hands acquire a common minus sign on cancellation. Swapping them therefore leaves a product at the two receivers. Conditional on the reports before the two phase tags, the two detectors are independent.

Write $a=\langle e_4,W(I-P)e_4\rangle$ and $b=\langle e_4,WP e_4\rangle$. The chance of tag 4 at the opposite home is $|a+b\exp(-2is\sum\phi)|^2$. The [reader](reader.py) recovers $P$ from $(U_1-I)/(\exp(-i\pi/6)-1)$ in the calibrated direction. It reads no cache, private ray or probability from the run. Every step uses the current holder's price and answer. On a shared transfer it switches to the recipient. Reordering disjoint contacts cannot change either word.

Every intermediate sign approval has the same chance in the two laws. Operation outcomes depend on prices, edges and loads. Before cancellation all displaced single measurements have the same probabilities as well, since only the upper signs changed. Induction therefore couples both runs through both last work replies. The [three spare halves argument](../../openwave/calorimeter/ARRIVAL.md) still gives almost sure cancellation on the opening edge. The spare halves pay for at most one unit edge. No face can release and no triangle lets the two signs cancel on an excursion. Undoing the last move is affordable. There is a uniformly positive chance of finishing in the next two offers from every such position.

## Calibration and uncertainty

On the first panel use only the sign replies at prices 3 and 3.5. If $k$ of $n$ are ready, the step is $-\log(k/n)$. The fitted steps at the four half-unit prices are 0.023186, 0.054263, 0.085339 and 0.116416 radians. Relative angles are twice these values with the sign convention above. The first two ready probabilities have simultaneous 99% intervals of 0.97234–0.98126 and 0.93332–0.95908. The [calibration](score.py) retains probabilities $p$ satisfying

$$
\frac{B(k+1/2,n-k+1/2)}{\pi p^k(1-p)^{n-k}}\le 200.
$$

Before a sign answers, the price and the sign are known. With fixed conditional chance $p$ at that price the ratio is a mixture of nonnegative likelihood martingales starting at one. Thus stopping at cancellation costs no extra factor. Sum the two tail risks of 0.005. The common step comparator uses the best of 4,096 equally spaced angles over one period on calibration tags only.

### Which count predicts the response?

The [first comparison](PLAN.md) gives 405,452 contacts per law. For the three reserved panels there are 58,146, 18,981, 1,200 and 61 sign approvals in ascending price order. The last two prices are extrapolations. Allow a new step $a+b(2Q-6)$ and search a full period of length $\pi$ in each coefficient, since all counts are integers. For each fixed alternative retain it if its tag likelihood is at least 1/100 of the frozen prediction. Conditional on the calibration and earlier marks the likelihood ratio against a true alternative has mean at most one. This gives a 99% set per specified family and comparison. Multiple searches do not carry a joint 99% guarantee.

The [numerical search](bounds.py) splits rectangles and upper bounds the log likelihood by two methods. Each factor is $c+\operatorname{Re}(z\exp(-2i(na+wb)))$. With half widths $h,k$ the argument before doubling moves at most $r=|n|h+|w|k$. Use the centre probability plus $2|z|\min(r,1)$, capped at one. Alternatively use a tangent to log at the centre probability floored at 0.001, adding the signed first derivatives before maximizing and bounding the quadratic remainder in probability by $2|z|r^2$. Keep the smaller bound with a numerical allowance of $10^{-7}$ per response. This search uses floating point. The separate stationary check below uses enclosing arithmetic.

| Data | Rule | Surviving intercept range | Increment per half |
| --- | --- | --- | --- |
| First reserved panels | Approvals | 0.02147–0.02685 | 0.02454–0.03759 |
| First reserved panels | Questions | 0.02147–0.02608 | 0.02224–0.03375 |
| Second run, all trips | Approvals | 0.02070–0.02685 | 0.02914–0.03375 |
| Second run, all trips | Questions | Empty | Empty |

The first run also excludes a common step and advancing only at the starting home in these families. The table shows enclosing projections. It does not assert that every pair in a rectangle fits.

### A check without a fitted question rate

The [second plan](WAITS.md) fixes the calibration before 252,536 new contacts per law. At fixed price 4.5 on every question at 0, no spare half is available elsewhere at such an offer. A nonterminal load turn involving the sign would require a funded partner. The only turn is therefore the last one at port 1. Here $\langle e_4,Pe_4\rangle=1/2$. For setting $d=2\,\text{choice}-1$, sign $s$, $n$ approvals and step $\theta$ the tag probability is

$$p=\cos^2(sn\theta+d\pi/12).$$

Within each group of equal sign, setting and question count condition on the number $k$ of hits among $m$ trials. Under independent outcomes with a common chance, every allocation has probability $1/\binom{m}{k}$. Under the frozen prediction divide the probability of the actual word by the coefficient of $x^k$ in $\prod_i(1-p_i+p_i x)$. The product of these conditional ratios again has expectation one under the control. Singleton and constant groups contribute a factor of one. The [calculation](waits.py) includes every group. The resulting ratio tests this specific control and gives no posterior odds for the law.

For a separate diagnostic take only doubles at 0 with no moves at constant price 3 in the changed-price panel or 4.5 in the first follow-up group. At the floor the sign cannot pay for a move out, so the same port formula applies. For each sample retain likelihoods at least 1/200 of the earlier prediction. The [independent calculation](certificate.py) recomputes the conditional scores and proves upper likelihood bounds outside the reported step intervals with 144-bit real ball arithmetic. It subdivides the full period from $-\pi/2$ to $\pi/2$, multiplying upper bounds for the observed factors. Each fixed design has error probability at most 0.005 under this response family. These groups were examined in the analysis and reuse the records. They provide no independent replication.

## Replay

The [generator](release.py) executes both Python laws separately. The local [Collider checkout](https://github.com/muellerberndt/large-defect-collider/tree/b07fd7d1359da63afd2a4ce163e7583ede3d5e72) hosted the runs. Its portable Unison kernel played no part. The complete OPH instruments and preparations here suffice for replay. Windows and Linux reproduced the same decompressed packets. All seeds, observer addresses and reserves are in the two plans.

Each participant group reports a setting, reply mask, outcome, incoming prices above the floor in halves, then any work and phase labels. The generator stores one copy with the first participant. It verifies single loads, stable faces, consent and dissemination of all twenty owner identities by neighbour union. The file order is one serialization of the reports. The predictor uses only the ordered contacts of each holder. There is no elapsed time assigned to the serialization or to dissemination.

| Packet file | SHA-256 after decompression |
| --- | --- |
| [Duet](../../openwave/remote_time/upper.bin.gz) | 380ec18fdc80eaad6d3d7015fff287fdf6604b25319fefe3a5c646281a2211e5 |
| [Counterturn](counterturn.bin.gz) | 2b68ab7d37bc8a0f0d4b0cdfa87a874d24adc96cdc26f0508f730fb09f1d0c68 |
| [Duet with more waits](../../openwave/remote_time/upper_waits.bin.gz) | 69803d71862d8c05eca2d1c3feb667291226a7109ae5d666ab25e16c89cbbd2a |
| [Counterturn with more waits](waits.bin.gz) | d0a69be6f9c0d668c7c8cfa20f73c00f56203255c6f1ef4cafb4520acb9271c0 |

~~~sh
python -m model.candidate_laws.duet.experiments.duet_counterturn.release
python -m model.candidate_laws.duet.experiments.duet_counterturn.release --waits
python -m model.candidate_laws.duet.experiments.duet_counterturn.score
python -m model.candidate_laws.duet.experiments.duet_counterturn.bounds
python -m model.candidate_laws.duet.experiments.duet_counterturn.waits
python -m model.candidate_laws.duet.experiments.duet_counterturn.rest
python -m model.candidate_laws.duet.experiments.duet_counterturn.certificate
python -m model.candidate_laws.duet.experiments.duet_counterturn.source --replay
~~~
