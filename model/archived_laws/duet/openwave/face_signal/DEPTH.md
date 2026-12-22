# How many releases have already happened?

[Preparation](TRAIL.md) · [Predictions](rates.py) · [Bounds](rates.json)
· [Lottery](draw.py) · [Counts](draw.json)

## 2a · Reading the first question at 6

Use the [eight-contact preparation to 10](TRAIL.md) with strict
setting 0, both signs and tag 4 on the receiving singles. Mark the
next question on face 4, summing over all its settings and answers.
It is stable, involves 6, 10 and 11 and has probability $1/48$.
Start 6's clock there. Start 0's count after its own last preparation
question. There are no further contacts at 0 in the prescribed prefix.
Home 0 has no question on the marker. Only the preparation is supplied.

After the marker keep the full proposal lottery. Count every reply at 6
through the **first question on face 5**, including a refusal. The five
participants can take the absolute oriented sum of the incoming edge
reports. Before the successive releases on 3, 8, 1, 9, 5 the possible
readings are respectively 1, 1, 1, 2, 3. Magnitude three identifies four
prior releases even if this question itself fails. A one cannot separate
the first three possibilities. An experiment that reads only the
occurrence of a payment loses this distinction.

Both signs give the same probabilities. No proposal after the marker
can move a sign. Upper hands remain upper, including under quiet turns.
With $h_i$ spare halves the ready probability is $d r^{h_i}$, where
$d=\exp[-(3-\gamma)/16]$ and $r=\exp[-1/32]$. The vectorised sampler
draws each setting with its integer weight out of 1,200 and independently
asks every participant. It keeps all waits and movements of reserve.
It sums over upper orientations since no later question reads them.
Four histories of each sign were also replayed contact by contact with
the full five-level instruments.

## The competition

In stage $j$ starting at 1 the available excess is $2j$ halves.
Before the final stage, success on the active face and **any** question
on face 5 are disjoint. With weights out of 1,200 the former has
$a=25d^5r^{\sum_{i\in f}h_i}$, the latter 25. Even with intervening
transfers the next decisive comparison favours the release with
conditional probability between the extrema of $a/(25+a)$.
Multiplying the history-uniform bounds gives

$$
\prod_{j=1}^{k}\frac{d^5 r^{2j}}{1+d^5 r^{2j}}
\le P(\text{at least } k\text{ releases before first question})
\le\left(\frac{d^5}{1+d^5}\right)^k,\qquad 0\le k\le4.
$$

| First reading | Count out of 131,072 | Prediction | Exact binomial interval, 99.5% |
|---|---:|---:|---:|
| At least two | 13,018 | .08464–.10396 | .09701–.10166 |
| Three | 5,852 | .03459–.04888 | .04306–.04628 |

The two intervals together have at least 99% coverage. The raw counts
for 1, 2, 3 are 118,054, 7,166, 5,852. First approval with release
occurred 4,926 times. The intervals for three and four preceding
releases are disjoint from each other and from those for two and five
in this serial family. That discrimination uses the specified offer
rates and excess bounds. A different preparation with a different
admission law need not give the same inference.

## Does reserve have to move first?

Stop at the first ordinary transfer or completion. Before a transfer
the only changes to prices are the successive face payments. Sum over
all $5^5$ choices of recipients. At each prefix the weight competing
with the active face is

$$
b=2d^2\sum_{i\to l,\ h_i>0} r^{h_i+h_l}.
$$

Recurse to each next payee with factor $a/[5(a+b)]$. To require no
earlier face 5 question either, add 25 to the denominator inside the
parentheses for stages one through four. At stage five use $a/(25+b)$
for success at that first question. The factor 25 already includes the
success. Stable proposals and failed offers have been summed out.

| All five before any transfer | Probability | Simulated count |
|---|---:|---:|
| Any payees | .04527546 | 5,966 |
| Last pays 6 | .00905509 | 1,218 |
| Last succeeds at first question on face 5 | .00529013 | 693 |

These are unconditional fractions **within the prepared panel**. They
exclude an explanation requiring a transfer of reserve between homes
to deliver the signal. Each face can still release stored work locally.

## 2b · A check on the two clocks

Both homes witness the last release. Through that event, call their
question counts $Q_i$ and ready counts $T_i$. Each has weight 165 to
be asked and they share weight 80. Before each proposal their expected
question difference is zero and the conditional second moment of the
increment is $2(165-80)/1200$. Summing to the shared event gives

$$
E[(Q_6-Q_0)^2]=(1-80/165)E[Q_6+Q_0].
$$

The success floor supplies finite moments. The inferred shared fraction
is .48192 against .48485. The residual of the displayed identity is
.230 ± .177 in squared questions. Mean questions are 39.291 ± .051 at
6 and 39.302 ± .051 at 0. Mean ready counts are 38.319 ± .049 and
38.357 ± .050. Errors are one simulation standard error. Neither
count measures distance or an external duration.
