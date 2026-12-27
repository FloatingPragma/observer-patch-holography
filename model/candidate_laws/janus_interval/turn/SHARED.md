# Can angular measurements tell how long a contact was active?

**Within a specified experiment, yes.** Readers with the endpoint angles recovered each of eleven counts of opportunities to turn. A blind comparison also identified which hands were paired and which moved independently. One reading at a single end cannot distinguish those two mechanisms. There is a sharp limit even with perfect statistics. Two different distributions of the elapsed counts give exactly the same endpoint readings.

This tests a change to the [turn instrument](README.md) of Janus Interval. Janus remains the reference and the final law is open. The count is local to the specified contact. The two measured phases have an irrational ratio, but both lose contrast. The [exact two-frequency theorem](../../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean#L63) needs vanishing phase deficits. It does not convert these readings into proper time.

[Plan](SHARED_PLAN.md) · [Rule](rule.py) · [Reader](angles.py) · [Experiment](shared.py) · [Readings](shared.json) · [Blind test](BLIND_PLAN.md) · [Surface survey](SURVEY.md)

## 1 · What is missing from the original hand?

Call the three signed directions of a word $b,a,p$. With ordinary fresh requests the mean of $p$ given $a$ is $a/3$. With only $b$ it is $b/9$. The second statement follows by applying the [same kernel](README.md#2a--calibrate-before-observing-the-next-response) twice. The corresponding qubit descriptions have log gaps $\log 2$ and $\log(5/4)$. Their ratio is irrational by prime factorization. Two ways of forgetting records need not be two moving hands.

Here is a test of the stronger claim that the input $p$ actually turns about either retained axis. If $p$ lies on that axis a turn cannot change it. The next signed answer cannot be $-p$. In the [original experiment](shared.json) on 24 free launches there were 21,120 comparisons, no such reversals on the $a$ axis and 216 on the $b$ axis. For $m$ steps about $a$, summing the three transition probabilities from $b$ through $a,p$ to $-p$ over $p=\pm b$ gives $(1-\cos(2\pi m/5))/108$. The [exact calculation](test_shared.py) checks each count. This excludes the proposed second rotation on the same retained input. It leaves the two conditional preparations intact.

### One comparison at both ends

Keep the second signed direction of the opening as a fixed local axis. Keep the third as a pointer. On each [contact reversal](../tail/README.md) compare the two ends' most recent second request axes. If the axes differ, advance both pointers by one place in their own positive five-cycles. Use the resulting pointer as input to the first ordinary question. Retain the pointer itself for the next move. Each end can reconstruct its turns locally from the words it has already received. The control compares the author's own first and second request axes instead.

The retention and the condition for moving are supplied. No frequency or probability is entered. Neither hand changes the first-sign products, the relayed openings or the time of settlement. The [orientation apparatus](PAIRED.md) changes no axis. On eight paired trials the signed histories survived sending a delayed signal and home 43 read the return at ten.

## 2a · What the angular detector sees

Select a preparation with one reversing contact per home throughout the book. Each pair gets one opportunity per comparison. Six unoriented axes give probability $1/6$ of agreement and $5/6$ of moving under the ideal independent draws. The local control has the same probabilities, independently at the two ends. A single trial can stand still even on an active contact.

For the local contrast use the opening axis $a$, opening pointer $p$ and first signed answer $r$ at the tested endpoint. For each of $p,r$ take the sign of its dot product with $a$ and use that sign to bring it to the positive ring. If either is axial, return zero. Otherwise record the slot difference $d$ from $p$ to $r$ in that ring and the product $\epsilon$ of the two signs. This needs no common zero of angle. Set $\zeta=\exp(2\pi i/5)$ and give this outcome the score $F=(18/5)\epsilon\zeta^d$.

After $s$ actual moves modulo five the probabilities are

$$
 P_s(0)=11/36,\qquad
 P_s(\epsilon,d)=\frac{5+\epsilon[1+4\cos(2\pi(d-s)/5)]}{72}.
$$

Indeed $p$ is oblique with probability $5/6$. For an oblique pointer the dot product with the specified answer is $\epsilon[1+4\cos(2\pi(d-s)/5)]/5$. The signed-answer kernel gives the formula. Neither the absolute slot nor the label of the axis remains in it. The signs entering this score compare directions with the opening axis. No product of the three first reports goes into this detector.

### Two modes and a check for independent motion

Summing the scores gives $\mathbb E[F\mid s]=\zeta^s$. At opposite ends the readout noises are independent given the moves. This calculation averages over the two opening pointers. The axes used by the trigger are independent of whether the pointers are oblique. For $n$ shared opportunities, put $\lambda_j=(1+5\zeta^j)/6$. Then

$$
 \mathbb E F_i=\lambda_1^n,\qquad
 \mathbb E[F_i F_j]=\lambda_2^n,\qquad
 \mathbb E[F_i\overline{F_j}]=1.
$$

On the local control the last two values become $\lambda_1^{2n}$ and $|\lambda_1|^{2n}$. The pair of readings therefore tests a common motion independently of the single-end law.

The phase advances are approximately 1.07938 and 2.37393 radians per opportunity. To see that the ratio is irrational, let $u_j=\lambda_j/\overline{\lambda_j}$. Substitution $\zeta\mapsto\zeta^2$ sends $u_1,u_2$ to $u_2,u_1^{-1}$. A relation $u_1^a=u_2^b$ for integers $a,b$ would give $u_1^{a^2+b^2}=1$. But the numerator $1+5\zeta$ vanishes on substituting $\zeta=-1/5$ modulo 521, while the denominator $1+5\zeta^4$ becomes $-24$. This substitution respects the fifth cyclotomic polynomial. Clearing denominators excludes every positive power equalling one.

The magnitudes per opportunity are 0.89892 and 0.70533. Even at perfect phase alignment the first two mean deficits are positive after any positive count. Dividing by the predicted loss of visibility would assume the count being tested.

### A limit on continuous interpretations

The exact one-opportunity first and second moments also rule out a stationary process of independent angular increments with identical half steps on the circle. For a common unit turn $Z$, equality holds in $|\mathbb E[(Z-\mathbb E Z)^2]|\le\mathbb E|Z-\mathbb E Z|^2$ for the ideal one-opportunity kernel. The support must lie on a line through the mean, here the chord joining $1$ to $\zeta$. Thus even allowing arbitrary angles leaves precisely those two points. Two independent identical half turns with two distinct support points $a,b$ would put $a^2,ab,b^2$ in the support. These are three points unless $b=-a$, which would give antipodal endpoints. One deterministic half turn gives just one point. This argument uses the exact kernel and assumes ordinary rotations with independent readout noise. A process with memory remains possible.

## 2b · Inferring activity without seeing the hand

For a fixed count $n$ the two-end table is the sum of $P_s\otimes P_s$ with weights for a binomial draw with $n$ opportunities and probability $5/6$, reduced modulo five. For independent motion use the product of the marginal tables. The readers pool releases at one endpoint. They never multiply likelihoods across successive readings of the same pointer.

In the first [comparison](shared.py) the 80 authors form 40 pairs. There are six possible matchings from the [stationary preparations](TRANSFER.md). With the matching supplied, the reader recovered every one of the eleven fixed counts in the shared experiment, using 14,400 endpoint pairs per count. It had to beat every other count through eleven and a motionless pair by a likelihood ratio of at least 12,000. All observations for a count come from the same 360 releases. Accuracy for a single pair does not follow.

Here are selected real parts of the measured means. Each cell gives the measurement followed by the prediction. The [checks](test_shared.py) include both components of all three means at counts 1 through 5 and 11. For the 72 real quantities take the simultaneous 95 percent Hoeffding radius $B\sqrt{2\log(2880)/N}$ with $B=18/5$ for one end and $B=(18/5)^2$ for a pair. This assumes independent ideal draws across pairs and releases at a fixed count. The actual seeds are deterministic replays.

| Motion | Count | One end | Pair product | With conjugate |
| --- | ---: | ---: | ---: | ---: |
| Shared | 1 | 0.422 / 0.424 | −0.505 / −0.508 | 0.985 / 1 |
| Shared | 3 | −0.712 / −0.723 | 0.304 / 0.235 | 0.927 / 1 |
| Shared | 11 | 0.257 / 0.238 | 0.070 / 0.012 | 1.084 / 1 |
| Local | 1 | 0.411 / 0.424 | −0.412 / −0.448 | 0.931 / 0.808 |
| Local | 3 | −0.755 / −0.723 | 0.520 / 0.518 | 0.439 / 0.528 |
| Local | 11 | 0.260 / 0.238 | 0.150 / 0.094 | 0.168 / 0.096 |

The local control uses 3,840 pairs per count. A score exceeding one is possible because this is an estimator of a moment. At eleven the second phase is too attenuated for a precise direct reading. The combined test uses the full table, including the contrast between the two hands.

With only the first reading and the contact chart the first test distinguished two of six matchings and one of six local controls at the same ratio. The rest were unresolved. In three local-control trials at distinct settings the first answers at opposite ends excluded opposite moves, which a shared first move could never produce. On 32 free launches there were 113 isolated first contacts. The [record](shared.json) gives their joint outcomes separately and the first readings by number of reversals. The single-partner model cannot generally be used on contacts with additional active neighbours.

### A second test with both labels withheld

Use [four fresh panels](blind.json) of 96 releases. Send the orientation signal from 43 at four, with 45 waiting two replies. Give the [reader](blind.py) only the 80 local contrasts per release and the chart. The seven alternatives at each count are six matchings and independent motion. Under the latter, changing the matching has no effect on the angular probabilities. The reader chooses among 77 hypotheses. It reports a tie below the same likelihood threshold.

| Preparation index | Later count | First reading alone | Later reading alone | Upper bound on failure at the later count |
| --- | ---: | --- | --- | ---: |
| 4 | 7 | 4 at 1 | 4 at 7 | 0.005479 |
| Independent | 8 | Independent at 1 | Independent at 8 | 0.018096 |
| 5 | 9 | Unresolved | 5 at 9 | 0.001864 |
| 3 | 11 | Unresolved | 3 at 11 | 0.000880 |

The first reading bound is one for each panel. To compute the bounds let $P$ be the true distribution of one array of contrasts and $Q$ a rival. Failure includes abstention. For a particular rival to prevent the truth from winning, its likelihood divided by the true likelihood must reach $1/12000$. Markov's inequality for the square root and a union bound give

$$
 \Pr(\text{failure})\le \sqrt{12000}
 \sum_{Q\ne P}\left(\sum_y\sqrt{P(y)Q(y)}\right)^{96}.
$$

Overlay the two matchings. Their alternating cycles partition the authors. If $A,B$ are the entrywise square roots of the two pair tables, a cycle with $2l$ authors contributes $\operatorname{tr}((AB)^l)$ by summing the index at each author. Multiply over cycles. Distinct matchings share eight pairs and give two other cycles of length twelve and two of length twenty. The independent alternative can use any pairing. The [integer check](test_blind.py) rounds each factor upwards. The bounds apply under the ideal draws and the stated hypotheses. They cannot exclude a different apparatus reproducing these same tables.

### What two moments identify exactly

With a common move count the first and second complex moments, their conjugates and the total probability invert the five-point Fourier transform. This identifies the law of the final place. For a random number of opportunities independent of the activation coins and supported on zero through four, the map to final places is triangular with diagonal $(5/6)^n$. Thus the elapsed count distribution is identifiable on this domain. This is an exact probability statement. The finite trials tested fixed counts.

Already on zero through five there is a tie. Give the counts 1, 3 and 5 weights 30, 2160 and 7776. Alternatively give 0, 2 and 4 weights 3126, 360 and 6480. Divide each list by 9966. The difference polynomial is $[(6x-1)^5-5^5]/9966$, which vanishes at every $(1+5\zeta^j)/6$. All endpoint probabilities agree despite different mean opportunity counts. This ambiguity applies to the restricted endpoint instrument. The intervening reports contain additional information.

Use the [replay commands](README.md#replay) for the full delivery and independent Collider checks. Neither the opportunity clock nor its phase is the modular flow of a region of the reconstructed field.
