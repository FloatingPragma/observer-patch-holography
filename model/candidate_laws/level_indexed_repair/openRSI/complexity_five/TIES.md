# Which shortest factors tie at three states?

**[PC-005056 · complexity five](README.md).** Of the sixteen binary words up to complement that require five states for certainty but lose this property on deleting either end, **ten** attain the three-state optimum $1/4$. Each of the other **six** has optimum strictly below $1/5$. A longer word containing a strict factor inherits its bound. Extending a tying factor can also lower its probability.

## Ten exact devices

Use the [three-state upper bound](THREE.md) and [tick proof](TICK.md). To attain it, use states numbered 0, 1, 2. The first two digits in each code are the equiprobable edges at state 0. The next two give the deterministic edges at states 1 and 2, respectively. An edge with digit $3b+j$ emits bit b and enters state j. The last digit specifies the initial state.

| Word | Code | Word | Code |
|---|---|---|---|
| 00001 | 12031 | 010011 | 13231 |
| 00010000 | 15021 | 010100 | 01312 |
| 000110 | 15041 | 0110010 | 14502 |
| 001011 | 14502 | 0110111 | 34231 |
| 0100101 | 12231 | 011100 | 15231 |

For example, starting at 2 with code 14502, the device emits 0 and enters 0. At its first visit to 0 it must emit 1 to match 0110010, and at the second it must emit 0. Either edge goes to 1, which emits 1 and enters 2. This gives probability $1/4$. The [replay](ties.py) counts successful paths for each code by allowing a redundant fair choice even at a deterministic state.

## Six strict bounds

Write $e_z$ for the probability of emitting 0 at z and $R_{bz}$ for the conditional distribution of the next state given the emitted bit b. An impossible emission may use any conditional distribution. This covers arbitrary correlations. Relabel states in nondecreasing order of $e_z$ and maximize over all starting states.

Enclose each parameter in a closed interval. Starting at the end of the word with three ones, bound the chance of each successively longer suffix. Suppose the existing bounds satisfy $q_i\ge q_j\ge q_k$. For a new first letter b from z, multiply the upper emission probability by

$$
q_j+H_i(q_i-q_j)+L_k(q_k-q_j),
$$

where $H_i$ and $L_k$ bound $R_{bz}(i)$ above and $R_{bz}(k)$ below. With the true row this expression is the conditional expectation of the three upper suffix values. The signs of the differences justify the two substitutions. Taking new upper bounds at each position can only enlarge the answer.

Start with unit intervals. If the maximum bound still reaches the cutoff, split one interval at an interior point and visit **both** closed halves. Propagate the ordering of emissions or the sum of a conditional row. A component is at least one minus the other two upper endpoints and at most one minus the other two lower endpoints. These operations preserve coverage. Which interval to split affects only the work. The function `split` favors a parameter used near opposite ends on different requests. Only `upper` and the covering recursion `cover` enter the bound.

The scale for interval endpoints is 64. Every probability in each interval is covered, including irrational values. Each suffix step multiplies the integer scale by $64^2$. A box closes only if the largest final integer is strictly less than $\lfloor64^{2|w|}/5\rfloor$.

| Word | Boxes including splits |
|---|---:|
| 0011000 | 4,841 |
| 0011010 | 3,255 |
| 001110 | 9,937 |
| 0101110 | 8,649 |
| 0111010 | 8,771 |
| 01110110 | 13,935 |

Run `python3 -IBS ties.py`. The check also reconstructs the entire list from [four-state deterministic streams](../four_states/audit.py).
