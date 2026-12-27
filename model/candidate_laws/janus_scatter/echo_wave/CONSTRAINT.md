# Working backwards from three comparisons

**Janus Scatter · echo experiment · 1 and 2a.** In a class of signed relays, two tests on sharp signs, one requirement on mean waves and a full information budget force the action probabilities. The [echo service](README.md) realizes them using two successive off-axis verdicts at the selected slot. This identifies a local response in the stated class. The choice of class and tests remains part of the design. The final law remains open.

[Enumeration](test_constraint.py) · [Reader of sharp signs](constraint.py) · [Budget](BUDGET.md) · [Independent panel](REFERENCE.md)

## 1 · What can act on the three signs?

Assume that a home chooses a signed permutation independently of its three incoming signs. Allow all 48. Require two predictions for every possible input.

* Three equal inputs give three equal departures.
* For two signs against one, the slot that held the odd sign sends the majority sign.

The first forces a common sign on all three permuted entries. With a positive sign no slot may be fixed, since that slot could hold the odd input. This leaves the two cyclic turns. With a negative sign every slot must be fixed, leaving reversal. All three possibilities pass. If a reader sees only one input triple, an input-dependent operation can agree on it without being one of these three fixed maps.

## 2a · What fixes the probabilities?

Keep the [first reader](BUDGET.md) and fair independent inputs. Write $p$ for the sum of the two turn probabilities. Suppose the reading maximizes entropy plus $k$ times mean crossings over the 16 allowed words, with $k$ unspecified. Given the same crossing count every word then has equal probability. Each turn has four words, so they occur equally often. This requirement matters. A deterministic turn alone preserves all lengths but singles out one direction of rotation.

Require the mean map to act positively on a uniform input and to attenuate every pattern by the same factor. Its eigenvalue on the uniform direction is $2p-1$ and on the two zero-sum directions it is $-(1-p/2)$. Equating magnitudes gives

$$
2p-1=1-p/2,\qquad p=4/5,\qquad g=3/5.
$$

Thus reversal and the two turns have weights $1,2,2$ out of five. Each turn word is four times as likely as each reversal word. A saturated budget assigns ratio $2^k$ to those words, so $k=2$. With the extra report of the second reader the same argument gives $k=3$. The wave fixes the response in either case. It cannot select the physical entropy reader.

## How many fresh verdicts are necessary?

Consider a decision made with a bounded total number of independent fair bits, including the second reports, and at most one Janus verdict. The decision has no access to the sampled pole, the draw count or internal randomness. The available axes give deterministic answers or probabilities $(1\pm1/\sqrt5)/2$. Allow adaptive choices from the bits and the independent fair second reports. Summing the probabilities of the leaves gives $a+b/\sqrt5$ with dyadic rational $a,b$. A rational answer requires $b=0$, so the probability $1/5$ is impossible.

Two verdicts suffice. Go from A to B and back to A. The chance of a changed verdict is $(1-1/5)/2=2/5$. Agreement of the two second reports halves it, giving reversal probability $1/5$. Otherwise the outward second sign picks the turn. This lower bound concerns the selected decision only. The panel also probes the other slots. Unbounded fair-bit sampling and a stored non-dyadic lottery lie outside the bound.

## Check with the steering reports withheld

Reuse the [reference panel](REFERENCE_PLAN.md) of 1,024 openings on 80 homes. This additional check is retrospective. At the first transfer take only the three incoming opening signs and the three sharp departures from the neighbours' copies. On a mixed input all three possible outputs differ. On equal inputs the two turns coincide.

| Service | Equal inputs | Split equal triples | Missed majority on mixed input | Mixed reversal | Mixed turns by direction | Outside the three maps |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Echo reversal | 20249 | 0 | 0 | 12244 | 24630, 24797 | 0 |
| Echo positive | 20249 | 0 | 12244 | 0 | 24630, 24797 | 12244 |

Among equal inputs 4,031 reversals were distinct from a turn. In the positive service the same cases are indistinguishable from turns. The positive control preserves unanimity but fails the second prediction. Enumeration over all inputs proves the restriction, while the panel checks the implementation. A signed classical relay still suffices.

From the repository root, with the shell variables from the [replay](REFERENCE.md#replay), run

~~~sh
python -B -m "$p.constraint" "$out"
python -B -m pytest -q -W error --confcutdir="$d" "$d/test_constraint.py"
~~~
