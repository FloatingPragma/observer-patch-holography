# Can fixed clocks hide different arrivals?

**Yes. Without a pulse, homes 1 and 28 keep their respective rates through twelve shared messages. In separate trials, homes 67 and 33 send a pulse in either direction. When the sender releases it at position one, the receiver first detects it at position seven or nine.** One opening comparison at each end predicts which. This is an experiment on the [alternate contact](README.md) of Janus Interval. Janus is the reference candidate and the final law is open.

[Plan](PAIR_PLAN.md) · [Reader](paired.py) · [Calculation](test_paired.py) · [Digests](paired.json)

## 1 · An exact constraint on the launch

Keep the notation of the [original clock test](../STATIONARY.md). A product column is a bit at each home. Let $x$ be the opening and $k=Lx$. For an edge $ij$ write $\delta x=x_i+x_j$ over the binary field. Write $\partial$ for the sum of incident edge values at each home, so $\partial\delta=L$. Products of columns below are pointwise.

The first disagreement always acts. Thus the first two angular profiles can agree only if $Lk=0$. Now write $a=\delta x$ and $b=\delta k$. The first two product columns are $x,x+k$. On the second update the memory $a$ suppresses some of the disagreements $a+b$. The contact decisions are $(1+a)(a+b)=b+ab$. Since $\partial b=0$, the third product column is $x+\partial(ab)$. Expanding at each home gives

$$
\partial(ab)=L(xk)+xLk+kLx=L(xk)+k .
$$

Therefore the third profile agrees exactly when **$L^2(xk)=0$**. For fixed $k$ this extra condition is linear in $x$.

On 80 homes take all 4,094 nonuniform profiles in the kernel of $L$. Each has 4,096 lifts before the extra test. Solve it on those affine spaces. Exactly 496 launches on 73 profiles remain. For each of these, directly stepping the contact bits for eight updates returns the last two columns to $x,x$ and empties the memory. Every intermediate profile agrees. These are all the solutions for nonuniform profiles on this chart. The recurrence returning to its initial data does not extend any actual book beyond settlement.

## 2a · What the clocks miss

The [earlier thirty-home profile](../STATIONARY.md#1--what-lets-a-rate-difference-persist) retains exactly eight launches. In the absence of a pulse all eight agree on every signed direction for every home at matched draws. The opening changes pole orientations only. For the later questions the choice between short and long stays the same and orientation leaves the verdict unchanged. Induction therefore gives the equality even between endpoints. The first signs can still differ.

In each no-pulse settlement, homes 1 and 28 compare the same twelve messages from 20. They keep the predicted short and long responses respectively through all eleven intervals. The comparison is within each run. It does not say that the words sent by 20 are the same across launches.

A pulse can change those responses. For example, on the alternate rule at seed 14820000 with opening `0xEEEEE`, a pulse from 67 at position one changes home 1’s last response from short to long.

## 2b · A signal in both directions

Use the [selected contacts](PAIR_PLAN.md) 67 and 33. At 67 compare the opening product with the first direct report from 65. At 33 compare with 53. Both tests give the same bit on each of the eight openings. They use no later signal or launch identity. In separate trials reverse one pole at the sender at position one. The receiver reports its first product different from its own opening. Positions number each home’s own entries from zero.

| Opening comparison | Openings | From 67 to 33 | From 33 to 67 | Original rule in either direction |
| --- | ---: | ---: | ---: | ---: |
| Agree | 4 | 7 | 7 | 7 |
| Disagree | 4 | 9 | 9 | 7 |

In all 48 settlements at seed 14820000 the [reader](paired.py) checks delivery. In every no-pulse control the receiver's product stays constant. For each pulse the receiver's whole earlier book agrees with its paired control. A directly received product differs at the first response. The whole-book comparison uses paired runs. The local prediction uses only the first direct comparison. The table covers the eight lifts on these selected contacts. It gives no general formula for a different route.

Even complete passive angular histories fail to determine these signal arrivals. The opening sign products resolve this ambiguity. The result requires neither hidden launch labels for the reader nor any assumption of physical length per contact. Equal outcomes in both directions on one pair do not establish a reciprocal metric. An interpretation as a response to a gravitational source would need independent evidence beyond the contact memory.
