# Can four answers keep a partition private?

Janus is the reference candidate for the repair law. The final law remains open.
[Plan](BLOCK_PLAN.md) · [Collider replay](block.mjs) · [OPH replay](block.py) · [Screen receipts](block.json)

## 1 · Which question did the probe answer?

The [pinned Collider](https://github.com/muellerberndt/large-defect-collider/blob/5d5f8d0ba25e476bd5c22aeb7787974d41160801/docs/kernel/janus.js) prepares a private tape before the first reply. It draws a probe for the original request, then replaces only the fields listed in a prepared input. This permits two different experiments.

* **Change the tape entry alone.** Set the first request to port 1 for every author. The old request was independent and uniform. Averaging the original probe weights over those requests makes each pole equally likely. On opening 0 the signs against 0 and 1 agree at eight poles out of twelve. The mean decision is $1/3$.
* **Change the calibrated question.** Also swap the bins of the old requested axis and the new one in the first private probe, taking lower port to lower port and upper to upper. This bijection preserves the exact [bin masses](law.py) for the corresponding question. When the axes coincide, keep the probe. Now the predicted mean is $g=1/\sqrt5$.

The first is a control with a different probe distribution. A request-only override can be useful for keeping a particular tape fixed. Its result need not have the law's calibrated frequencies. No change to the original kernel or archive is required.

## 2a and 2b · Observer comparison

For each group of four authors the preparer chooses $X=(+,+,-,-)$ or $(+,-,+,-)$ and one common sign. These choices cycle equally often across the screens. Positive means opening 0 and negative means its opposite, port 3. Every screen uses the same pattern for its five consecutive groups. The observer sees neither the preparation label nor the random stream. The experimenter supplies the labels separately for scoring. We use a blind rule on one group, with no access to screen order or other groups.

At homes 0 and 19 compare the four first decisions on the sealed pages after full delivery. For each request $q_i$ and decision $w_i$ read $Y_i=w_i\,\mathrm{sgn}(u_0\cdot u_{q_i})$. Report the partition with equal first two opening signs when $Y_1Y_2=+1$. The contrast averages $X_iY_i$. The parity is $Y_1Y_2Y_3Y_4$. There are 1,024 complete 20 home screens per preparation. The ordinary oblique subset keeps groups in which all four original requests were off the opening axis. The other ordinary groups remain in the full total.

| Preparation | Groups | Contrast | Expected | Partition correct | Expected | Parity | Expected |
|---|---:|---:|---:|---:|---:|---:|---:|
| Ordinary, all | 5,120 | 0.5531 | 0.5393 | 3,314 | 64.54% | 0.0992 | 0.0846 |
| Ordinary, oblique | 2,402 | 0.4665 | 0.4472 | 1,472 | 60.00% | 0.0816 | 0.0400 |
| First request only | 5,120 | 0.3478 | 0.3333 | 2,782 | 55.56% | 0.0480 | 0.0123 |
| Calibrated first question | 5,120 | 0.4508 | 0.4472 | 3,078 | 60.00% | 0.0273 | 0.0400 |

For contrast $c$ the four variables $X_iY_i$ are independent signs with mean $c$ under independent tickets. Their law does not depend on the preparation label. In the ordinary arm each request has probability $1/6$ of an aligned axis, giving $c=(1+5g)/6$. All arms predict accuracy $(1+c^2)/2$ and parity $c^4$. At $N$ groups the simultaneous 95 percent Hoeffding radius for twelve predictions is $\sqrt{\log(480)/(2N)}$ for both the contrast and the accuracy, twice this for parity. This gives 0.0246 or 0.0359 for the first two statistics. Conditioning on the oblique subset retains independence. The tests count each group once, regardless of how many observers have it.

### Why the pair gives the optimal blind score

For one group of four decisions with common contrast $c$, average over its hidden global sign. The difference between the two laws at $y$ is

$$
P_0(y)-P_1(y)=\frac{c^2}{8}(y_1-y_4)(y_2-y_3).
$$

On the four nonzero entries the likelihood difference has sign $y_1y_2$. The total variation distance is $c^2$, so the stated detector is optimal for equal priors on this interface. The full ordinary comparison here groups over the requests after correcting orientations. A detector using their actual alignments could have a different score. The result gives no bound on arbitrary preparations.

In the calibrated experiment a single decision carries no partition information. A pair still predicts the partition on 60.12 percent of trials. Any correction requiring these records to hide that partition fails even though every one-site response is calibrated. The four openings are classical preparations. This measures a leak in their delivered records. It makes no claim that the four homes prepared an entangled state.

## 2a and 2b · Hiding the partition also loses it

In the [fourth preparation](BLOCK_PLAN.md) we change the correlations between the private probes. This is a supplied preparation, separate from the independent tickets. No repair step changes. In each group select one of four positions uniformly. Give that position a negative mask sign and the other three positive signs with probability $1/2+g$. Otherwise reverse them all. For each slot draw from the calibrated distribution at request 1, conditional on the comparison between 0 and 1 giving its assigned mask sign. The [preparer](block.py) makes these choices independently of the openings before the first service.

Every slot still has the original pole law because each mask has mean $g$. If $x$ is the opening pattern and $y$ the four decisions, the probability of $y$ given $x$ is

$
\Pr(y\mid x)=\begin{cases}
(1+g\,x\cdot y)/8 & \prod_i x_i y_i=-1,\\
0 & \text{otherwise}.
\end{cases}
$

For either partition, averaging over its unobserved fair global sign gives probability $1/8$ on every odd string. Conditional on the masks the orientations of the poles are still independent and fair, so the two individual pulses reveal no further information. This privacy statement is for one four-author group. The shared label and global sign in this experiment could leak through comparisons **between** groups. Never count them as independently prepared labels. The pair score, mask product and contrast within each group cancel the global sign and partition exactly, so their noise comes from independent groups.

On another 1,024 complete screens the contrast was $9080/20480=0.4434$. The partition detector was correct on $2544/5120=49.69$ percent of groups. It scored $2576/5120=50.31$ percent on the second pages, orienting their decisions relative to port 1. The parity was $-1$ in every group. For these four tests the simultaneous 95 percent radius is $\sqrt{\log(160)/(2\cdot5120)}<0.0223$ for the three variable means. The average of the four signed products in one group is either $-1/2$ or $1/2$.

At the first signed reset each author keeps the signed requested axis as its next input. Its distribution is already fixed by the released reply. All later private tickets are fresh. Therefore every subsequent **own** page of these four authors, given their first replies, is independent of the initial label. The old pages persist but no later detector on these four page streams can recover a perfectly hidden label. This last assertion assumes the fair hidden orientation and no other groups, receipts from them, preparation log or shared seed. It applies to this particular native reset. A protected memory needs a further response that remains available after the reply.

### Audit with the complete journal

The single-group restriction matters. The first entry of one group and the second entry of another share a hidden orientation. Their product cancels it. When each group's mask is independent, this guess is correct with probability $(1+g^2)/2=3/5$. The retrospective score was 1,217 of 2,048. On two fresh arms the [reader](block.mjs) used groups 0 and 1 and groups 2 and 3. It also tried the second reports, which add a transmission factor $(1+5g)/6$ per author.

| Orientation | First reports | Prediction | Second reports | Prediction |
|---|---:|---:|---:|---:|
| Shared | 1,223 / 2,048 | 0.6000 | 1,045 / 2,048 | 0.5291 |
| Private to each group | 1,027 / 2,048 | 0.5000 | 1,016 / 2,048 | 0.5000 |

The simultaneous 95 percent radius for the four scores is $\sqrt{\log(160)/4096}<0.0353$. The second readings alone lack the resolution to separate the two predictions. With independent fair orientations the first group distributions multiply given the partition and each is identical for both labels. Subsequent tickets are independent and every delivery is a copy of the resulting pages. Thus the **whole delivered journal** is independent of the label in the ideal private-orientation preparation. This statement concerns the public records on these tapes with the trial order and seed withheld. The separate comparison with a common orientation shows why testing one group is insufficient.

## Replay

The [kernel](block.mjs) checks the three source hashes after newline normalization, settles each complete sphere and extracts each recipient's delivered seals. The [independent Python run](block.py) uses the Janus service and three orders. Each receipt records the first seed, number of screens and SHA-256 of concatenated binary [full-history digests](network.py) in increasing seed order. Histograms are by partition in the stated order, then by the four signs as bits, negative one and first sign most significant. Both implementations agree on all six hashes and all counts.

From OPH, with a checkout of [this Collider revision](https://github.com/muellerberndt/large-defect-collider/tree/5d5f8d0ba25e476bd5c22aeb7787974d41160801) at the location named by the environment variable below, run

~~~sh
node model/candidate_laws/janus/block.mjs "$LDC/docs/kernel"
python -B -m model.candidate_laws.janus.block
python -B -m pytest -q model/candidate_laws/janus/test_block.py
~~~
