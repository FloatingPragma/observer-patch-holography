# One occasional question recovers the two writers’ entropy

A and B each record a bit. Z dates their neighbour’s acknowledged report on its own receipt clock. **Even with unequal writer frequencies, Z and one neighbour recover the complete distribution of the four writer words.** On Z’s 20th or 22nd receipt the word is respectively 00 or 11. On the 21st, Z asks the observer at its third door whether its 38th journal entry was a receipt. A receipt gives 10 and an issue gives 01. That entry belongs to the causal past of the acknowledgement. Z’s clock alone admits either answer on the 21st. The neighbour’s extra bit resolves it. The two notebooks can be compared afterwards. [Earlier independent calibration of the neighbour’s entry](../../README.md)

**Observer measurements and consensus (2a, 2b).** We continued the same width-five Level 202 driver through W grants 145–192 on the ordinary and early-peer settings. W and its peer supplied exposure orders from adjacent bilateral tickets dated on their own clocks. For all 28 qualifying pairs we ran the two exposure orders, with the writers’ donor jobs early or late, giving 112 freshly settled specimens. The reader independently checks the bits detected at A and B against the Z/neighbour reconstruction on every specimen. The conditional extra question was needed in fractions 2/5, 2/7, 1/7 and 2/9 of the early specimens. All late controls agreed on 00. Choosing one ordering or both changes the source distribution. The same reconstruction works for either choice.

## What two anonymous dates can measure

The prediction frozen before these runs used only the probability *Q* that two acknowledgement dates have the same parity. Count all ordered pairs of dates in a given list, with replacement. If the two words within each parity class occur equally often, the writer entropy in nats is ln 2 + h((1 + √(2Q−1))/2), where h is binary entropy. Indeed, if t is the even-date fraction, then Q = t² + (1−t)² and h(t) is unchanged on exchanging t and 1−t. On the four distinct [optical signatures](../README.md), same-signature probability under this paired law equals Q/2. The last column below tests dropping the balancing exposure while keeping the same Q.

| W grants and peer preparation | Q from Z | Predicted entropy | Writers, both orders | Writers, original order alone |
|---|---:|---:|---:|---:|
| 145–168 ordinary | 13/25 | 1.366159 | 1.366159 | 1.332179 |
| 169–192 ordinary | 29/49 | 1.291417 | 1.291417 | 1.277034 |
| 145–168 early | 37/49 | 1.103263 | 1.103263 | 0.955700 |
| 169–192 early | 53/81 | 1.222853 | 1.222853 | 1.060857 |

For arbitrary frequencies the formula gives an upper bound because the conditional entropy within each parity class is at most ln 2. The both-late control measures zero entropy at Q = 1, where the upper bound is ln 2. Using the full date already leaves uncertainty only inside the 21st-receipt class. If that class has fraction m, writer entropy lies between the measured date entropy and that entropy plus m ln 2. Reading the neighbour’s one bit within that class closes the gap. These are exact counts for finite experimental lists. The driver’s adjacent tickets can overlap.

## What a compensating area would have to measure

Consider the [four-word measured preparations](../../../README.md) with signed correlation x = 2t−1. At x = ±3/4 take the direct and crossed samples. At x = ±1/4 take each complete sample pooled with the measured product sample. On this family the four word probabilities are affine in x. Any common instrument that reads up to three independent specimens and reports a mean therefore has a polynomial response in x of degree at most three. Expand the mean as a sum of its fixed conditional readings times products of the word probabilities. The instrument can read every notebook, depend on specimen order and use independent randomness. The conclusion requires its conditional response given those words to be independent of which mixture supplied them. The counted work area and volume of the enrolled tetrahedron coincide in the four preparations. [Region and work ruler](../../README.md)

Mix a small fraction ε of the product into each preparation, replacing x by (1−ε)x. The initial entropy slope is x atanh x. After absorbing a single constant area coefficient into the polynomial, the generalized-entropy slope is

    r(x) = x atanh x − x(u + vx + wx²).

Averaging the slopes of opposite references leaves x atanh x − vx². At x = 1/4 and 3/4, subtract nine times the first average from the second to cancel v. If every absolute residual is bounded by M, this combination is bounded by 10M. Thus at least one absolute slope is **at least (3/80) ln(189/125) ≈ 0.015503748 nats per unit ε**. A quadratic response attains the bound with equal and opposite residuals at the two magnitudes. [Checked residual inequality](Residual.lean)

This excludes simultaneous stationarity about these four references for any such mean boundary detector and a common normalization. A nonlinear function of the probabilities can reconstruct the entropy itself, as the dates illustrate. Assigning its negative to area would impose stationarity by definition. The gravity chain still needs an independently measured proper boundary at fixed proper volume and a physical selection of the stationary reference. It allows a different gravitational prediction if only one of these four preparations is stationary.

[Acquisition plan](PLAN.md) · [Native notebooks](books.json.gz). Run `python3 -ISB read.py` for the window, control and bound checks. In the simulator environment `python -IB acquire.py` regenerates the archive. From the RER Lean project, run `lake env lean /absolute/path/to/Residual.lean` to check the finite inequality.
