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

## Replay

The [kernel](block.mjs) checks the three source hashes after newline normalization, settles each complete sphere and extracts each recipient's delivered seals. The [independent Python run](block.py) uses the Janus service and three orders. Each receipt records the first seed, number of screens and SHA-256 of concatenated binary [full-history digests](network.py) in increasing seed order. Histograms are by partition in the stated order, then by the four signs as bits, minus coded one with the first sign most significant. Both implementations agree on all three hashes and all counts.

From OPH, with a checkout of [this Collider revision](https://github.com/muellerberndt/large-defect-collider/tree/5d5f8d0ba25e476bd5c22aeb7787974d41160801) at the location named by the environment variable below, run

~~~sh
node model/candidate_laws/janus/block.mjs "$LDC/docs/kernel"
python -B -m model.candidate_laws.janus.block
python -B -m pytest -q model/candidate_laws/janus/test_block.py
~~~
