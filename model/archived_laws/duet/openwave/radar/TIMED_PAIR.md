# When does observer 1 see a full unit paid?

Changing only the pairing of two incoming polarizations changes both the
probability of payment on the first question and the mean number of ready
ticks at 1. The difference survives hiding the two final tags and the
setting. It is small. These are calculated probabilities on the finite
[Duet law](../../SPEC.md).

## 1 · A matched meeting with no spare reserve

Use the [floor experiment](FLOOR_PAIR.md). Launch opposite signs at 0 and 2,
with reserve 3.5 at 0, 2, 3 and 4, 3 elsewhere and blank edges. All other
hands start at $e_4$. Keep openings where the first questions of the two
launch pairs move 0 to 4 and 2 to 3, in either order. Both displaced singles
report 4. The next question of 3 and 4 is their shared strict repair, with
both ready. Each incoming sign has two ready marks. Write the input hands
using the inverse of the intended movement so that the arriving rays are

* **equal**, 33 or 44 with equal probabilities, or
* **different**, 34 or 43 with equal probabilities.

Here 3 and 4 denote upper basis rays. Each single has exactly the same
distribution in both arms. Either sign assignment works. The final
setting remains fair. For $p=\exp((\gamma-3)/16)$ and
$q=\exp((\gamma-3.5)/16)$ the match probability in the ordinary lottery is

$$
2(13/420)(13/335)(26/250)q^4p^2(0.9633131314\ldots)
\simeq 0.00018405.
$$

The denominators count slots touching at least one still required
participant. The last factor is the joint displaced-tag probability,
independent of the arm. The contrast below is conditional. Scoring zero
on every miss multiplies it by that common exposure.

## 2a · The payment clock

After the meeting use every offer from the ordinary lottery. Only face 0
(0, 1, 2, 3, 4) can initially release a unit. Observer 1 records whether
its first such question pays anyone, and counts these questions and its own
ready replies through the first payment, including waits for partners and
the paying question. Requiring 1 itself to receive the unit divides each
success probability by five. The race compares payment with the first
ordinary reserve transfer. It needs the transfer reports of 3 and 4.

| Reading | TT | TD or DT | DD | Equal | Different |
|---|---:|---:|---:|---:|---:|
| Pays before transfer | .6300094072 | .6422429760 | .6550719172 | .6487225655 | .6486667493 |
| Pays on first question | .6100018343 | .7145393963 | .8370052368 | .7777332220 | .7760524459 |
| Mean questions | 1.6290635116 | 1.3960041367 | 1.1941172813 | 1.2984702033 | 1.2955477796 |
| Mean ready ticks | 1.5900932681 | 1.3626728193 | 1.1656568840 | 1.2674903453 | 1.2646399222 |

The equal arm pays more often immediately **and** takes longer on average.
Shuffling the two inputs independently gives the midpoint of each contrast.
Total work and the recipient distribution alone miss the pairing.

To see why, the probability of terminal tag 4 for incoming 4 or 3 is
$(2\pm\sqrt3)/4$ for either setting. The swap sends the input from 4 to
the report at 3. Tag 4 stays in the upper sector D. The other two possible
tags each give the same passive mixture of D and the triplet ground ray T
with weights one half. All later comparisons here respect these sectors.
In T,D order at 3 and 4 the two weight tables are

$$
W_{\rm equal}=\frac1{64}\begin{pmatrix}7&9\\9&39\end{pmatrix},
\qquad
W_{\rm different}=\frac1{64}\begin{pmatrix}1&15\\15&33\end{pmatrix}.
$$

Both marginals give D with probability 3/4. The four middle responses in
each calculation are averaged with these weights. A classical mixture of
preparation labels suffices.

## 2b · Matching and verification

The matching event is the strict meeting recorded by 3 and 4. Both take
part in every face-0 question, so 1 can align its records after comparison.
The first transfer must involve 3 or 4. This orders the race. No elapsed
time between distant homes, free photon or geometric speed follows.

[The calculation](timed_pair.py) retains the two mobile half units at 210
possible unordered pairs of homes, including coincidences. Other homes
stay upper. For each stock $h$, the backward effect obeys

$$
1200 X_h=B_h+\sum_{\rm continuing}w K^\dagger X_{h'}K .
$$

Here $w$ counts proposal slots and $K$ is the native branch. Stop at any
face-0 question for first success, at payment or transfer for the race,
and at payment for both counts. For success use the approved face effect
as reward. For questions and ready ticks use $25I$ and $25p_1(h)I$.
The paying weight is at least $25/e$ since the total reserve on the face
is at most 16 and scores are nonnegative.

[Independent interval substitution](timing_bound.py) checks the three
210-stock systems and one initial race equation. Each endpoint requires a
triplet block and one upper scalar. In the joint 16-dimensional representation
each residual entry is below $10^{-10}$. The stopping bound and the error
of evaluating the initial effects give
$16\,10^{-10}/(25/e)+10^{-12}<2\,10^{-10}$ per table entry before rounding.

Run from the repository root with the evaluation environment.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.timed_pair
python -B -m model.candidate_laws.duet.openwave.radar.timing_bound
~~~

[What else can 1 infer from this clock?](PAYMENT_READER.md)
