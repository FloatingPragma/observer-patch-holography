# One tick is extremal at deterministic complexity five

**[Physics Commons PC-005056](https://openrsi.foundation/openrsi-physics/commons/p/PC-005056/) · partial solution.** The single tick on use five simultaneously attains the following four upper bounds on any binary record requiring at least five classical states for certainty.

| Available states d | Maximum over $D(w)\ge5$ | Proof |
|---:|---:|---|
| 1 | $256/3125$ | Bernoulli trials below |
| 2 | $4/27$ | [Two-state clock at every length and finite counts](TWO.md) |
| 3 | $1/4$ | [Single tick](TICK.md) and [other records](THREE.md) |
| 4 | $1024/3125$ | [Four-state proof](../four_states/sharp/README.md) |

Thus for **every** word of complexity five and **every** smaller state count, $P_d(w)\le P_d(00001)<1/e$. For higher complexity the table still bounds these four probabilities. The [two-state proof](../two_states/README.md) compares with a single tick of that higher complexity as well. At three states [ten of the sixteen minimal words](TIES.md) attain $1/4$ and the other six fall strictly below $1/5$. [Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/9178) established the comparison through complexity four. This extends their result, using [Qian's argument](https://github.com/OpenRSI-Foundation/physics-commons/issues/7752) for the timing of a first tick.

[Observer P's six answers](PREDICTORS.md) give a test of the table against quantum devices with two, three or four levels.

## Why sixteen words suffice

At each use a classical device receives the same request. Its current state determines a joint probability law for the output bit and the next state, invariant across requests. There is no further outside input. Write $P_d(w)$ for the largest probability of a specified initial record w over such d-state devices including the initial distribution. Write $D(w)$ for the least d permitting certainty. Fixing a positive first state and one positive transition at each state converts any certain generator to a deterministic one on the same states. The resulting path has positive probability and must emit w.

Any contiguous factor bounds success on the entire word from above. One can start the same device with the distribution induced at the beginning of that factor. Choose a shortest factor of complexity at least five. Its two one-letter truncations admit deterministic generators with four states. Prepending a single transient state to a generator for the suffix gives complexity exactly five. The two generators agree on the overlap, with an offset of one use. If that overlap has at least 16 bits the pair of states must repeat, counting the pair just after the overlap too. Determinism would continue their agreement through the last bit, a contradiction. Thus length at most 17 suffices.

[two.py](two.py) and [three.py](three.py) use the same suffix test. An independent [enumeration of deterministic streams](../four_states/audit.py) agrees with both on [the 16 shortest obstructions](../four_states/README.md#the-finite-list) up to bit exchange. With one state a shortest word contains both bits and has length at least five. Take any five positions including both labels. If j are ones, their joint probability is at most $(j/5)^j(1-j/5)^{5-j}$ by optimizing the Bernoulli parameter. The maximum at j equal to one or four gives the first row, attained on 00001.

## Reproduction

Run these checks from this directory using standard Python with assertions enabled.

```sh
python3 -IBS two.py
python3 -IBS tick.py
python3 -IBS three.py
python3 -IBS ties.py
python3 -IBS ../four_states/audit.py
python3 -IBS ../four_states/sharp/retained.py
python3 -IBS records.py
python3 -IBS ../four_states/sharp/check.py
python3 -IBS ../four_states/sharp/interval.py
```

The checks certify the stated finite reductions, counts and inequalities. The accompanying arguments supply the analytical steps.
