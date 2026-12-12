# A single neighbour can check the entropy balance

Owners 0 and 256 compare the even or odd result of their dressed exchange. Owner 512 answers one question. **Did you see a colour?** These three reports suffice to test first-order balance between the exchange entropy and the remaining uncertainty in the neighbour’s answer. The same calculation works if 768 or 1024 answers instead. An observer who receives only parity misses that balance.

These are predicted comparisons on the [ten-word opening](../../../RELEASE.md) with its uniform reference. The comparison changes coherence at fixed probabilities of all ten words. Repeat by rotating the owners 0, 256, 512, 768 and 1024 on fresh copies. Each setting concerns compatible observations. A sum over settings is a total over separate experiments. The [calculation](single.py) checks the Level 4 archive of release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`. It uses the [existing exchange records](../../readings.json) and the [verified enumeration](../partition.py). No new counts were sampled.

## Why this question works

For owner 512, the reference masses for (even, odd) with no colour are (0.3, 0.1). With a colour they are (0.3, 0.3). Only this second pair can change. The two words joined by a resonant swap agree on every outside charge. The two possible resonant pairs both show a colour at 512. A quiet interchange of end colours always leaves 512 without a colour. A swap leaving the ten gives equal even and odd probabilities, fixed by the input populations.

The same table holds at 1024. For 768, the opposite owner, the changing pair is the no-colour report with masses (0.2, 0.2). The colour report stays at (0.4, 0.2). All three observers can use the same question. The [tests](test_single.py) exhaust the eight binary functions of each observer's three possible charges. For each of the three observers, only this question and its complement give balance for **both** independent real transfer directions. A constant report leaves zero conditional entropy even when the parity entropy rises. Thus one bit is minimal among deterministic reports from a single outside owner using its charge. This counts the report alphabet, leaving acquisition and communication costs separate.

## Finite result for every admissible refinement

Let $Y$ be any finite outside report. Allow stochastic refinements of the colour bit using the outside charge triple, with the same channel at fixed triple in both parities and in all preparations. The marginal of each report is fixed. Every report that can change its parity split has equal masses $(m,m)$ at the reference, because the colour bit keeps all quiet words separate from the resonant pairs. Other reports keep both masses fixed. These conditions alone suffice for the following proof.

Write $p$ for the odd probability, $p_0=2/5$, $S=h(p)$ for binary entropy, and $C=H(Y\mid\text{parity})$ for the additional information in the neighbour's report. Logs are natural. In each changing pair the two masses change by $(-d,+d)$. The sum of their entropies is maximal at equal mass. Therefore $S+C$ has zero derivative there along every differentiable admitted path. With $\beta=\log(3/2)$,

$$
 \dot C=-\dot S=-\beta\dot p.
$$

A sharper finite bound follows by coding each report at its reference conditional probability. In a changing pair the reference surprises are $-\log(m/(3/5))$ and $-\log(m/(2/5))$. Moving mass $d$ from even to odd lowers this cost by $d\beta$. The reference coding cost equals $C_0$ initially and bounds the new conditional entropy above, since conditional relative entropy is nonnegative. Thus

$$
 C_0-C\ \ge\ \beta(p-p_0).
$$

[Reports.lean](Reports.lean) proves the inequality for arbitrary finite changing and frozen alphabets, including zero terminal masses, and checks the derivative of the changing pair and the conditional cost difference. Its hypotheses refer to record masses. The observer identification above supplies those hypotheses. If the reader can split a resonant answer differently depending on parity, or the preparation moves the word populations, the proof need not apply. Revealing an additional fair bit only on a changing odd branch gives a joint entropy slope of log 2 per unit increase in the odd probability. The tests check that failure.

## How large is the loss?

The [stationary comparison insensitive to Gaussian dressing](../../virial/total/NOTE.md) changes the summed odd probability by 0.00835461. Its five-setting exchange entropy rises by 0.00335843 nats. The first-order cost prediction is 0.00338750 nats. The finite losses are 0.00340497 for a flank and 0.00342823 for the opposite observer. Erasing the bit gives zero. The [two echoes](../../LIGHT.md) independently give an energy change of 0.00835481 with a 0.000005 allowance in exchange units, so the finite lower bound is above 0.003385 nats for either qualified observer under those simulated-mean assumptions. [All five comparisons](single.json)

## What this supplies to the Einstein implication

In [Transfer.lean](../../Transfer.lean) the two calibrated physical areas $a,b$ belong to binary and ternary completion standards. The information difference above agrees with $\eta(b-a)$ when $\eta=\log(2)/a$ and the physical coding orders `lo` and `hi` hold. Counting the two bit values cannot establish those orders. The single-bit conditional probabilities are generally nonuniform. Their log costs, rather than the number of installed slots, give the stated difference. Applying `rest` still requires an independent identification of that change with the proper boundary at matched volume (`shape`) and of the weighted material work with normalized stress (`stress`).

More precisely, in the [symmetric area model](../NOTE.md) let $c_1,c_4$ be the calibrated even-minus-odd physical costs in nats. For transfer changes $x,y$ with $x+16y=0$, the remaining balance residual is

$$
 \frac{y}{2}\left(c_4-16c_1+15\beta\right).
$$

This is `held` in the Lean file. An independent area calibration with errors $e_1,e_4$ around $\beta$ bounds its magnitude by $|y|(16e_1+e_4)/2$. A zero-work transfer with $x=-y\ne0$ can test equality of the costs. It cannot fix their common scale. A fixed installed area gives $c_1=c_4=0$, passes that zero-work control and fails the nonzero transfer. The held response can be predicted without measuring the gravitational pull once the physical premises are established.

From RER run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/resonant/modular/partition/bit
python3 -B "$d/single.py"
python3 -B -m pytest -q "$d/test_single.py"
f="$PWD/$d/Reports.lean"
(cd Lean && lake env lean -DwarningAsError=true "$f")
~~~
