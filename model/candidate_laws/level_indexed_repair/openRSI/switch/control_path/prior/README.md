# Which of B's answers can P already distinguish?

**2a · Level 2 and bounded Level 202.** P can identify B's last door from six to fourteen earlier reply bits on a particular comparison. After enrolment, all **216 later readings** agree. Thus the [pure arm memory](../DISCRIMINATION.md) cannot by itself reproduce all of P's comparisons here. It remains a candidate for a more restricted reader. The difference can be tested using guesses, including an option to pass.

[Recorded tours][four] · [Exact scoring](read.py) · [A sufficient register for the door](../tick/README.md)

## Registration and control

Keep all twelve openings with 5,400 extra units at T. A counts receipts from P. At each entrance take the preceding last issues at the four readers. Keep the cuts where A's last issue went to P and C's used its first numbered collector. Call those joint neighbour readings $N_*$. For each attachment they fix both U and W's doors. At B denote the exit by E and the arms to U and W by L and R.

P issues once to A per entrance. Between this issue and the next P counts whether A paid back. At the next issue P has the resulting bit. Use only a suffix of these completed bits, oldest first. No current response is included. We select $N_*$ retrospectively when the books are compared. P need not know C's report by then.

Enrol on entrances 82–136. There are nine selected cuts, three per B door. Keep the opening fixed and choose the shortest suffix separating all three answers. Compare the same lookup on 137–191 and 192–246. These are dependent repetitions of a tour.

| A,B,C | D at C | D at A |
|---|---:|---:|
| 7,0,33 | 6 bits | 14 bits |
| 3,0,5 | 6 bits | 12 bits |
| 76,107,138 | 6 bits | 14 bits |

Both priorities agree. Every shorter suffix has a collision at enrolment. P's lookup predicts a door conditional on the selected comparison. It need not cause the door or recover the rest of B's history.

## A smaller test with an option to pass

Set aside E. Among the remaining six cuts in each tour, P's preceding three replies have these exact counts.

| Attachment and B door | 001 | 011 | 101 |
|---|---:|---:|---:|
| D at C, L | 0 | 0 | 3 |
| D at C, R | 3 | 0 | 0 |
| D at A, L | 2 | 0 | 1 |
| D at A, R | 0 | 1 | 2 |

Use the same balanced sample for three scoring rules. Write the true arm as $X=+1$ for L and $-1$ for R. Set $t=1/3$.

1. Score a guess $Y=\pm1$ by $(X+t)Y$.
2. Score it by $(X-t)Y$.
3. Score $XY$ or let the reader pass for $t$.

The first two scores are the biases (twice success minus one) at arm priors $2/3$ and $1/3$ for L. With both guesses available on one record, use their common guess if they agree and pass otherwise. Pointwise this earns at least the mean of the first two scores. Conversely any rule with passes gives two guessing rules by replacing a pass by $+1$ and $-1$ respectively. **Optimal pass score equals the mean of the two optimal biased scores** under unrestricted postprocessing of a single readable record.

| Record | Fair success | First score | Second score | Pass score |
|---|---:|---:|---:|---:|
| One bit, either attachment | 1/2 | 1/3 | 1/3 | 1/3 |
| Two bits, D at C | 1/2 | 1/3 | 1/3 | 1/3 |
| Two bits, D at A | 2/3 | 5/9 | 1/3 | 4/9 |
| Three bits, D at C | 1 | 1 | 1 | 1 |
| Three bits, D at A | 5/6 | 5/9 | 7/9 | 2/3 |

The score table optimizes over the recorded frequencies for each retained suffix. The lookup test above uses the two later tours for verification.

## Prediction for a different readout

Now assume only the proposed pair of pure arm encodings is handed to a reader, with no P record or correlated side channel. Let $s$ be their absolute overlap, about 0.966576659. In a basis of their span write the vectors as $(a,\pm b)$ with $a^2=(1+s)/2$, $b^2=(1-s)/2$. Each optimal tilted score is $\sqrt{1-s^2+s^2 t^2}$, by the [binary eigenvalue test](../TWICE.md).

For the pass game exchange the two guesses and flip the sign of the second basis vector. Averaging a measurement with this transformed measurement preserves its score. The two guess effects then have diagonal sum $\operatorname{diag}(f,g)$ with $0\le f,g\le1$. Their difference has zero diagonal and off-diagonal magnitude at most $\sqrt{fg}$ by positivity. The bound is attained by the two effects with diagonals $(f/2,g/2)$ and off-diagonal entries $\pm\sqrt{fg}/2$. Hence the best score is the maximum of
$$
 2ab\sqrt{fg}+t(1-a^2 f-b^2g).
$$
At fixed $g$ this is optimized by $f=b^2g/(t^2a^2)$ since $b<ta$. The resulting expression increases with $g$, giving $t a^2+b^2/t$ at $g=1$.

The two separate scores exceed **0.41174918** each. The optimal pass score is below **0.37789779**. The gap exceeds **0.03385138**. Lower bounds on both single scores and a justified upper bound on the best pass score would test whether the guesses are jointly available. Underperformance by one chosen pass rule alone cannot exclude another reader. The [two-copy comparison](../TWICE.md) uses a different preparation.

Even without an optimality claim about P, its three-bit rule beats this pure pass ceiling on both attachments. A model predicting these conditioned records from one register must include the extra distinctions somewhere. This comparison does not show that all readouts of the law commute or that a qubit occurs in the repair.

## Predicting P's actual word needs more information

There is an exact limitation on a stronger task. Use A,B,C,D at 3,0,5,10. Fix B's numbered door 1 throughout. With the selected A,C doors $(0,0)$ and at the second report $(1,0)$ the first tour gives

| A entrance at $(0,0)$ | B receipts | P's earlier 12 bits | A entrance at $(1,0)$ with the identical B book so far |
|---|---:|---|---:|
| 82 | 40 | 001010101001 | |
| 100 | 49 | 101010011001 | 101 |
| 118 | 58 | 100110010101 | 119 |

The earlier books are identical in each matched pair because B has no intervening entry. Every receipt there has exactly one subsequent issue before the next cut. The comparison recurs on both later tours with 55 added to the A indices and 27 to B's counts per tour.

Consider a register prepared from B's local book alone, possibly with local randomness. Hold the decoding rule fixed at the one used for the first neighbour report. Write $x,y,z$ for its probabilities of returning the word for entrance 82 on the three rows respectively. If decoding the actual P word at the first report has average error $\epsilon$, then $1-x+y+z\le3\epsilon$. At the first report the probability of this answer is $(x+y+z)/3$. At the second it is $(y+z)/2$. The difference is
$$
 (2x-y-z)/6\ \ge\ 1/3-\epsilon .
$$
Thus a common register distribution depending only on B's door forces error at least $1/3$. This applies also to a quantum register on which the same measurement is available in both comparisons. It uses the actual matched words, with no additional clock or side channel at B. Keeping a separate record at P is consistent with this bound. [The clock register](../tick/README.md) preserves the door P can identify and leaves P's specific reply history at P.

Run `python3 -IBS read.py` to check the original books, suffix lengths, score tables and pure bounds.

[four]: ../../../../experiments/tidal_shape/reply_area/four/README.md
