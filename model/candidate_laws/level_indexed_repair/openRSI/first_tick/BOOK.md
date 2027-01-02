# A sequence from observer 19 that needs 19 states

**2a · PC-005056 and OW-03 calibration.** On the [704 settings](../clock/threshold/README.md) of the supported pulse comparison, observer 19 can write a bit for each gap between successive receipts from 8. A specified short segment is possible with certainty at 19 internal states of an autonomous classical predictor. At 18 states or fewer the chance of the specified segment is at most $(18/19)^{19}$, about 35.8 percent. This is the [one-tick comparison](SHARP.md) at the same deterministic complexity.

## What counts as a tick?

Use level-indexed repair v0.1, bounded Level 202, seed 1486, with the same registered sponsors and purchases. Count at 19 only. Write 1 if exactly one outgoing triple intervenes between two receipts and 0 for two triples. The first 101 receipts give 100 bits. The clock is the local receipt index. These observations need no flight time, metric or phase assignment.

Put $i=20+2s$ for shift s. The first three ones are at positions $i,i+1,i+19$, counting from one. Starting at $i+1$ take the following specified word, with r selected for the schedule. In the even and further panels take $r=2n-1$ for spacing n. In the uneven panel use 3 and 9 for sequences 0 and 1 respectively. The length is fixed before evaluating its probability. These are retrospective tests on the archived records.

$$
w=1\,0^{17}1\,0^r1 .
$$

| r | 3 | 5 | 7 | 9 | 11 |
|---|---:|---:|---:|---:|---:|
| Settings | 256 | 128 | 128 | 160 | 32 |

An 18-state machine guaranteeing the long gap after the initial 1 would have to visit 18 distinct states from the first zero through the second 1. Only one can emit a 1, so the initial 1 uses this same state. Its next gap would then recur. This argument uses the [deterministic reduction](README.md#which-continuations-break-every-cycle) for certainty. A 19-state machine uses a separate initial state and the 18-state chain. After the second 1 it returns to the point on the chain with r zeros left. Hence $D(w)=19$.

By [the long gap theorem](SHARP.md), $P_{18}(w)\le c_{18}$. On the single tick $0^{18}1$ an 18-state chain with advance probability $18/19$ achieves $c_{18}$ by waiting exactly once. This proves the comparison without asserting equal probabilities for the two words.

The full 100-bit record also requires the initial $0^{i-1}1$ with $i\ge20$. This disjoint first part has probability at most $c_{18}$ by [Qian's result](https://github.com/OpenRSI-Foundation/physics-commons/issues/7752). Whatever distribution is left after success, the selected segment still has the proved bound. Thus each specified full record has probability at most $c_{18}^2$, about **12.8 percent**. The 14 distinct full records have complexities from 48 through 81. The [full-record comparison](peak/RECORDS.md) now gives the strict inequality against the tick at each of those complexities for all memory sizes through 18, plus 43 further cases.

The predictor may start with knowledge of the setting and phase. Each subsequent request is identical, with one time-independent output and transition rule and no further external input. A device receiving the actual traffic from 8 is outside that class. The 704 settings are deterministic tests. No likelihoods are multiplied across settings and no independent physical oscillator is established.

[One predictor for all the records](DEVICE.md) needs 458 states for certainty with a fixed update and setting-dependent initialization. This comparison also covers a quantum predictor with the same limit on persistent memory.

Run [sharp.py](sharp.py) here with `python3 -IBS sharp.py`. It reads the books through the [turn counter](../clock/threshold/read.py), checks the positions and complexities, verifies the quadratic bounds and compares the long-gap case split with deterministic complexity through length 13 and eight states. The [clock replay](../clock/threshold/README.md) also checks the underlying reports and fitted timing.
