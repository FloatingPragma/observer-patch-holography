# Four exterior readers can recover two hidden surveys

**2a and 2b · [Prediction and proof](exterior.py) · [Dated reports](exterior.gz) · [Acquisition](date_exterior.py) · [Native check](four_cycles.gz)**

Can four observers say which of X and Y has the greater conditional entropy without seeing either centre or any of their neighbours? On the [two twelve-worker instruments](README.md) they can. They need a comparison across three books if the cycle labels have been lost. The prediction assumes neither equal payee frequencies nor equal weights across starting classes.

## The observations

A grants one unit per trial, admitting the next only after clearance. At the cut before each grant, each exterior observer reports the number of its last outgoing door, including distinct doors to collection. Record only the first report and each change, dated by the number of completed grants at A. These shared dates come from the protocol. They carry no elapsed-time calibration.

| Placement | X and Y, withheld | A, position 1 | Exterior positions 4, 5, 7, 9, 10, 11 in order |
|---|---|---|---|
| Level 2 | 38, 33 | 37 | 56, 100, 7, 129, 64, 134 |
| Bounded Level 202 | 12, 5 | 25 | 44, 46, 3, 29, 16, 48 |

Use any common probability distribution over the 126 rooted cycles of 865 entrances. Give all entrances in each cycle equal weight. For a triple of observers, tally the three door numbers at matching dates, then pool the tallies. A table has at most 27 cells and total 865. Discard the order of those dates and which cycle contributed to a cell.

| Exterior reports, by position | Exact prediction |
|---|---|
| (4,5,7), (4,5,9), (4,7,9) | Both joint tables of the centre’s payee and its three neighbours’ door numbers. This gives the conditional probabilities on every positive row and both entropies. |
| (7,9,10), (7,10,11) | Y’s whole table and all fourteen contact counts at X and Y. At each centre these count three individual marks, three simultaneous pairs and one triple. Mark a link when either end last paid the other. |
| (4,7), with **one cycle at a time** | Both tables. The nine-cell tally takes 84 distinct values on each placement. Apply the lookup before pooling. |

For a shorter calculation of the [pair sums and triple counts](WEIGHTS.md), also send (7,9,11) with the second line. [Five direct formulas](direct.py) give those counts and the pair-sum difference using cell coefficients of magnitude at most 34 and final divisors of 1 or 3. The replay verifies the formulas on every cycle. The second line alone uses exact rational elimination.

Without A’s dates the six complete exterior receipt and issue strings, taken from the start of the measured cycle through its end, have only 45 distinct joint values on Level 2 and 27 on bounded 202. There are more distinct pairs of hidden tables on each placement. Thus the dates or some further information matter even with separate cycles. This control omits the preparation and prior books.

## How pairwise agreement can miss a reversal

Take the two [lists of cycle multiplicities](panels.json) for the given placement. They agree on **all fifteen exterior pair tables, all fourteen contact counts and even the full Y table**. X’s probabilities differ. To distinguish the two lists it suffices to count how often 4, 5 and 7 all report door zero.

| Placement | Cycles in each list, counting repeats | All three zero, first and second lists | $865(H_Y-H_X)$ in first list | In second list |
|---|---:|---|---|---|
| Level 2 | 3,604 | 94,133 and 94,866 | $(-0.014,-0.013)$ | $(0.005,0.006)$ |
| Bounded 202 | 3,524 | 197,402 and 199,293 | $(0.042,0.043)$ | $(-0.020,-0.019)$ |

The lists reuse recorded cycles. They are exact comparisons, with no claim about how often these lists arise. Conditional entropy in nats uses the pooled counts. For total $M$, sum $m\ln m$ over positive neighbour rows, subtract the sum over positive joint cells, then divide by $M$. The replay writes $m=2^k u$ with $1\le u<2$ and uses $2\sum_{j=1,3,\ldots,31}r^j/j$ for $\ln u$, $r=(u-1)/(u+1)$. The same series at $r=1/3$ gives $\ln 2$. Each remainder is below $3/3^{33}$. Rational bounds on $865H$ are accurate to $10^{-10}$. Neither reversal is possible under [simultaneous conditional uniformity](WEIGHTS.md).

The comparison borrows the question of preserving smaller marginals from Qingyun Qian’s [PC-11460 construction](https://github.com/QingyunQian/OpenProblemHunter/blob/0b3883641ece81157a00e3c54f8cd799bd6b7c5e/problems/PC-011460-result/proof.md). Here we searched for integer changes to starting frequencies that preserve the recorded totals. All readings coexist in classical books. The conclusion concerns which comparisons survive pooling.

## Why three triples are necessary and sufficient

List the cycles by their least twelve-door tuple in chart order. For every observed cell form the row of its 126 counts. The three triples in the first line have rank 57. Each of the 108 hidden rows is a rational linear combination of these rows. The replay constructs the coefficients and evaluates them using only exterior counts. Linearity proves the prediction for arbitrary common mixtures, including unknown real weights.

Conversely, all exterior pair rows together have rank 71. Appending the hidden rows raises it by ten. Even after adding **any two** of the twenty exterior triples to the pairs, the hidden rows still raise the rank by at least three. The reader checks all 190 choices. A missing row gives a direction annihilated by the observations that changes the hidden table. It has zero sum because a complete pair table totals 865 in every cycle. Perturbing the uniform mixture a little in both directions gives two positive mixtures with those same observations. This proves minimality for pooled simultaneous tables of up to three exterior readers. It gives no lower bound for ordered or differently encoded messages.

## Replay

Run `python3 -IBS exterior.py`. It constructs the prediction from the door chart and separated payment rule, reads the six exterior reports for all 252 preparations, then opens the signed books and checks every predicted cell. Verification matches the dates independently by tracing each grant through directed receipt ordinals. Run `python3 -IB date_exterior.py` with the model dependencies to repeat acquisition on the seed 1477 work charts. The four archived cycles share one preparation. Only the first is used here.

This permits a check of the entropy premise of the [work comparison](../../../experiments/tidal_shape/reply_area/three/SURFACE.md) from disjoint books. Selection of the sampled cycles on a free release, conversion to proper area and a gravitational response to the measured source remain open.
