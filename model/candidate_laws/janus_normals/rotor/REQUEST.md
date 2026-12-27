# Can an ordinary question carry the fresh sign for free?

**Janus Normals · early request · 1, 2a and 2b.** Yes, in pulse count and permanent pages. On the contact from 8 to 0, home 8 can put the sign in a question it already asks. The two collectors can now read the sign too. The question has to travel earlier and home 0 has to keep it pending. The final law remains open.

[Plan](REQUEST_PLAN.md) · [Exchange](request_kernel.py) · [Reader](request.py) · [Counts and digests](request.jsonl) · [Tests](test_request.py)

## One pulse does two jobs

**1 · Substrate.** In the [challenge control](CHALLENGE.md), 8 sends its first pair to 0, gets confirmation, then sends a fresh sign $z$. Later it asks the third question at 0. Keep just the line of that question at booking. Call 8's signed first answer $v$. Upon confirmation, 8 chooses the orientation $Q$ of the line for which

$$
 \operatorname{sign}(v\cdot Q)=z.
$$

It sends this question immediately. No two ports are perpendicular, so one and only one orientation works. Home 0 takes the sign from the delivered request and the first page. It reads $zv$ at its **second** comparison. It uses $Q$ itself for its **third**, without requesting it again. The same rule acts at every return contact. No extra sign appears in either endpoint's permanent record. This changes the order of transmission and retains a pending request, both design choices.

The ordinary [return dependencies](../return_net.py) suffice. Each first action sends its own early request without depending on an incoming one. A second reply using a return already waits for that first action. All later dependencies are unchanged. The Collider counts 21 pulses per home on average before collection, including relays. Relative to the challenge this saves 11 pulses on 20 homes and 60 on 80. The [pulse trace](test_request.py) checks the individual transmissions on 2 to 0 and 8 to 0, including the two earlier pages. The unsigned line and fair sign together use the same choice of twelve outcomes as an ordinary uniform request. The replay discards the old orientation. The new fair choice and its timing are supplied.

## Why the last answer survives

**2a · Measurement.** Compare against the challenge with the same unsigned lines, signs and private probes. If $Q$ reverses, the [probe menu](../law.py) is unchanged because it uses absolute projections. The first report $x$ on the third page uses the earlier answers and that probe. It does not use the orientation of $Q$. The second report $y$ changes sign, so $w=xy$ does too. In the reader's order the only possible change on the page is

$$
 (Q,w,x,y)\longmapsto(-Q,-w,x,-y).
$$

Thus the signed answer $wQ$ is identical. The first two pages are identical too because the sign recovered from the third request equals the original challenge sign. Each receiver uses only the sign in the second comparison. Both sine readings in the [circuit test](LOOPS.md#read-the-two-phases-independently) survive. This is a calculation with matched draws. The tests below use the ordinary delivered pages to score the predictions.

## A choice fixed by a prediction

Write $r$ for the second signed answer. With a fresh uniform second question the ordinary detector gives $\mathbb E[r\mid v,z,Q]=zv/3$. For fixed $v$ and a fixed question line there are two possible codebooks that communicate a fair sign with certainty. They interchange the two orientations. Choosing the orientation above maximizes the expected projection onto the return question, since $zv\cdot Q=|v\cdot Q|>0$ on every line. A randomized choice can attain the same maximum only by making this choice with certainty. The maximization criterion is an explicit design objective. The records test the prediction it selects.

For an independent uniform line, one out of six lines coincides with the incoming axis. The other five have absolute projection $1/\sqrt5$. Hence

$$
 \mathbb E(r\cdot v)=0,\qquad
 \mathbb E(r\cdot Q)=\frac{1+5/\sqrt5}{18}.
$$

An answer blind to the fresh orientation under this preparation gives zero for the second mean. Seeing the question **alone** could make that mean positive. On oblique pairs subtract its component. Then

$$
 \mathbb E\big[r\cdot(zv-Q/\sqrt5)\mid |v\cdot Q|=1/\sqrt5\big]
 =\frac{1-1/5}{3}=\frac4{15}.
$$

At fixed $Q$ the five possible oblique choices of $zv$ average to $Q/\sqrt5$ by the fivefold rotation. A rule using only $Q$ and independent local draws gives zero here. The tests require uniform independent inputs and the prepared positive first tags.

Although the sign of the late question now enters the early comparison, its **line** remains independent given the input and sign. Each line occurs once among the six orientations allowed by that sign. Its second moment is still $I/3$. The late comparison has the same signed direction for both orientations. This justifies using the late sine detector despite the earlier disclosure.

## What the two collectors read

**2b · Shared history.** Collectors 0 and the highest address each have both pages after settlement. They can check the inferred sign and the second answer without a separate receipt. The first two panels below reuse the seeds in the [challenge data](challenge.jsonl). Their full control digests and phase counts match. The [comparison](request.py) checks the page relation above on every home in both versions, including every sign recovery. The last two panels are new.

| Homes | First seed | Settlements | Third pages reversed in paired comparison | Matched second axes | Wrong with sign | Wrong ignoring sign |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 52000000 | 1024 | 5597 | 1934 | 0 | 946 |
| 80 | 52100000 | 4096 | 122846 | 40910 | 0 | 20364 |
| 20 | 52200000 | 1024 | — | 1872 | 0 | 954 |
| 80 | 52300000 | 4096 | — | 40698 | 0 | 20260 |

On the new 80-home releases, homes 8 and 0 had 676 matches of the incoming and second axes. Include all 71 contacts across both sizes in the direction tests. The oblique test retains 9408 of 11264 comparisons on 20 homes and 204977 of 245760 on 80.

| Fresh reading | Prediction | 20 homes, mean and interval | 80 homes, mean and interval |
| --- | ---: | ---: | ---: |
| Along $v$ | 0 | −0.0051 [−0.0378, 0.0276] | 0.0018 [−0.0052, 0.0088] |
| Along $Q$ | 0.1798 | 0.1800 [0.1474, 0.2127] | 0.1782 [0.1711, 0.1852] |
| Transverse to $Q$ | 0.2667 | 0.2624 [0.2267, 0.2982] | 0.2659 [0.2582, 0.2736] |
| Early sine | 0 | 0.0901 [−0.1636, 0.3438] | −0.0054 [−0.0423, 0.0316] |
| Late sine | 0.5878 | 0.5737 [0.2951, 0.8523] | 0.5924 [0.5520, 0.6329] |

The [plan](REQUEST_PLAN.md) gives simultaneous 95 percent intervals for these ten means. Endpoints round outwards. For the direction scores, each link uses distinct first inputs and independent local draws under the preparation model. A home can send on one link and receive on another. Its second signed direction depends on its predecessor's first direction and its own fresh draws. Its own first direction does not enter that comparison on the prepared branch. The phase scores use the [conditional sampling argument](LOOPS.md#read-the-two-phases-independently). The 419 and 19811 accepted circuits supply 2095 and 99055 early readings, then 1737 and 82554 late readings respectively.

## What does the change establish about time?

In this service the early request travels where the challenge pulse used to travel. The third pair answers a request already present. The forward and reverse batch counts in the [deadline proof](CHALLENGE.md#can-different-rates-rescue-immediate-use) therefore apply unchanged. With the new 80-home intervals and the same assumptions of a steady turn, regularly spaced local marks and reciprocal stationary batch costs, the unrounded endpoints give

$$
 \bar D\ge 1-\frac{405U}{121L+40U}>0.812 .
$$

Even with different clock rates, up to five pulses per batch allow at most $3/4$ of the total interval budget for the forward transmissions. The mean fraction in additional delays must then exceed **0.062**. The hypothesis requires the turn to start after the receiver can use the input. A detector using a table at readout need not follow it.

There is also a simpler explanation of the settled pages. Draw $Q$ uniformly in advance, independently of $v$. Send it before confirmation. On receipt of the first pair, home 0 already knows the product and can form $z=\operatorname{sign}(v\cdot Q)$. For every fixed $v$, the map from a line and a fair sign to $Q$ is a bijection. Thus this alternative gives exactly the same joint distribution of $(v,Q,z)$. Coupling the remaining probes gives identical settled pages and collections. No statistic of those books can date the choice. This alternative changes the order in the proposed transport account.

To distinguish the two, let 8 reverse the orientation by a fresh independent local choice after confirmation, keeping the line fixed. A receiver acting on the earlier orientation alone cannot track that choice. On a matched axis the early request service predicts a reversal of the second signed answer with certainty when the orientation flips. The sender needs its own record of **when it exercised that choice** to test this distinction. The passive books do not supply it. Even establishing the order leaves [buffering](CHALLENGE.md#when-would-the-five-clocks-agree) open. No proper time or particle mass follows.

## Replay

The [temporary Collider variant](request_kernel.py) and the separate Python implementation settle each whole sphere using the [pinned kernel and preparation](../RESULTS.md#replay) with the changes above. The paired runs also repeat the full challenge experiment. For each panel the [record](request.jsonl) stores the journal and page digest over openings, the number of reversed third pages where paired, the circuit and phase counts and the link totals. Each link lists sender, receiver, matches and errors. The last histogram stores bins for $r\cdot v$, $r\cdot Q$ and $v\cdot Q$, in [increasing order](EARLY.md#replay), then the count.

~~~sh
set -o pipefail
m=model.candidate_laws.janus_normals.rotor
d=model/candidate_laws/janus_normals/rotor
python -B -m "$m.request" "$OPH_REPLAY_KERNEL" | diff "$d/request.jsonl" -
python -B -m "$m.request"
python -B -m pytest -q -W error --confcutdir="$d" "$d/test_request.py"
~~~
