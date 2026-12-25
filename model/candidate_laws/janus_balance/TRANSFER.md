# Can the receiver answer a question chosen after transfer?

On the 20 home screen, home 5 prepares one of twelve directions. Its next reply goes to home 0. Home 0 uses that reply to prepare a fresh input and then asks a new question. Home 2 repeats the transfer from home 0. Repeating the original question can look perfect. When the receiver chooses independently, a fresh comparison on the prepared input gets the sign right about two thirds of the time on the first hop and a little over half on the second.

[Plan](TRANSFER_PLAN.md) · [Janus Balance implementation](transfer.py) · [Receipts](transfer.json) · [Exact and sampled checks](test_transfer.py)

This is an experimental law. Janus is the reference candidate and the final law remains open. The sign test probes what one transfer preserves. It cannot establish or exclude a particle by itself.

## 2a · Bound the reader before choosing the repair

Prepare $p=\pm u_i$ with a fair sign and uniform choice of six axes. Keep the preparation label for scoring. After the sender has committed its message, let the receiver learn $i$ and ask for the sign. Equivalently, choose a uniform preparation and an independent uniform native question, scoring the subset where they lie on the same axis. Conditional on selection each of the twelve preparations has the same chance and the question orientation gives no information about the sign. Score relative to the chosen orientation.

Assume that **everything carrying information about this one input** to the restricted reader before the question is a classical transcript $j$ with the [single-input effect representation](DERIVATION.md). Thus $\Pr(j\mid p)=a_j+p\cdot b_j$, $\sum a_j=1$, $|b_j|\le a_j$. All further information used by the reader must be conditionally independent of the input given that transcript and the question. Include any available shared key in the transcript before testing these assumptions. They need not hold on an unrestricted journal.

Let $s_{ij}\in[-1,1]$ be the mean sign returned on axis $i$ given $j$. For success probability $P$ the average contrast is

$$
2P-1=\frac16\sum_j b_j\cdot\sum_i s_{ij}u_i .
$$

* **Any guess.** Maximizing the norm of the inner sum over the cube takes it to a corner. The [six-axis bound](DERIVATION.md#1--one-private-switch-implements-the-converse) gives $1+\sqrt5$. Since $\sum_j|b_j|\le1$, success is at most $(1+(1+\sqrt5)/6)/2$, about 76.97 percent. More copies of the same transcript cannot improve the bound.
* **A prepared qubit.** If the receiver must first prepare one qubit with vector $r_j$ and later make the ordinary sharp measurement, then $s_{ij}=u_i\cdot r_j$. The six outer products sum to twice the identity, so $2P-1\le 1/3$. Success is at most two thirds. This applies also to randomized preparation because $|r_j|\le1$.

Both bounds are sharp. Choose a uniform independent sending axis, ask its sharp question and send the signed direction $d$. The [enumeration](test_transfer.py) sums the two encodings on each axis to give

$$
\Pr(d\mid p)=(1+p\cdot d)/12 .
$$

An unrestricted reader takes the sign of $d\cdot q$ on learning $q$. The response mean is $(1+\sqrt5)p\cdot q/6$, by the same sign table. A receiver preparing $d$ instead measures a mean $p\cdot q/3$, since the twelve outer products sum to $4I$. Both saturate their respective bounds. A further independent sharp comparison whose signed direction alone is passed on multiplies both contrasts by another third. This last loss is specific to the repeated protocol. Forwarding the original message intact preserves its existing performance.

## 1 · What is actually transferred

Use the [six disjoint paths](transfer.py) in each book. Calls to the same switch use fresh tickets.

1. At the opening a source selects a uniform preparation with twelve equal scalar outlets. Its signed tag sets the new input. The public opening report identifies that input. Set aside this report and its copies for scoring.
2. At the next service the source receives an independent uniform sharp request. The signed answer $d$ reaches the next home on the following delivery.
3. That home has kept a certain input on 0. Its sharp question on 0 returns positive with certainty. Registering the outlet on port $d$ prepares that signed direction. Only now draw the independent measurement question. A reader can compute the best sign guess from the offer and the question. The fresh detector must use the recorded product of this new measurement.
4. Use this last reply as the offer for the second transfer. The service and readout are identical. In the control the measurement question repeats the port of the incoming offer at both hops.

The [reader](transfer.py) receives the immediate offer and new reading. It has no argument for the opening label. The scorer separately extracts that label from an opening report delivered to each receiving home. The replay verifies the setting, registration, sign, delivery and agreement on the preparation. Schedules give the same books. The full journal also contains the opening and hence permits perfect identification by lookup. Masking the label defines a restricted experiment. No physical secrecy is claimed.

## 2b · Compare the readings

Each preparation uses 1,536 complete books with 9,216 path trials. Select the trials where the receiving question and the preparation have the same axis. Selection is used only for scoring. The columns count correct answers. Under the independent ticket model the conditional two-sided Hoeffding radius for eight scores at 95 percent simultaneous coverage is $\sqrt{\log(16/0.05)/(2n)}$. It is below 0.044 for every row. The comparisons share data.

| Question | Hop | Selected | Sign guess | Fresh reading | Opening lookup |
|---|---:|---:|---:|---:|---:|
| Independent | 1 | 1,543 | 1,153 | 1,021 | 1,543 |
| Independent | 2 | 1,513 | 884 | 837 | 1,513 |
| Repeated | 1 | 1,514 | 1,514 | 1,514 | 1,514 |
| Repeated | 2 | 1,514 | 1,514 | 1,514 | 1,514 |

The fresh fractions 0.6617 and 0.5532 agree with $2/3$ and $5/9$. The sign guesses 0.7472 and 0.5843 agree with the corresponding predictions 0.7697 and 0.5899. Copying the earlier axis correlates the sending measurement with the final question. Reading the preparation directly exposes side information outside the specified transcript. Both shortcuts evade the bound for a known reason.

**Consequence for law design.** Protecting a classical transcript can keep all its signs intact. As long as that transcript is the entire input-dependent resource, has qubit effects and precedes an independent choice, this cannot reproduce sharp transport on every axis. A candidate claiming better transfer must identify what else carries information, which measurement equivalence fails, or how the choice can influence the sender. A stable classical label remains possible. Coherent transfer, persistence through encounters, localization and rest energy still require independent evidence.
